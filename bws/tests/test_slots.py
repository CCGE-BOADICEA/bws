"""
Tests for the bulk calculation slots (slots.py) and their use in the model web-services.

© 2026 University of Cambridge
SPDX-FileCopyrightText: 2026 University of Cambridge
SPDX-License-Identifier: GPL-3.0-or-later
"""
import fcntl
import json
import os
import shutil
import tempfile
from unittest.mock import patch, PropertyMock

from django.contrib.auth.models import User, Permission
from django.http import UnreadablePostError
from django.test import TestCase
from django.test.utils import override_settings
from django.urls import reverse
from django.utils.encoding import force_str
from rest_framework import status
from rest_framework.authtoken.models import Token
from rest_framework.exceptions import Throttled, ValidationError
from rest_framework.request import Request
from rest_framework.test import APIClient

from bws.slots import BulkSlots, is_bulk, slot_dir

TEST_DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')
MULTI_FILE = os.path.join(TEST_DATA_DIR, "multi", "d1.bwa")    # 2 pedigrees
SINGLE_FILE = os.path.join(TEST_DATA_DIR, "d0.canrisk")         # 1 pedigree


class SlotsTestMixin(TestCase):
    """
    Use a temporary slot directory, and limits small enough to test with the test data:
    more than 1 pedigree is bulk, 1 bulk request per account and 2 in total.
    """

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.limits = override_settings(CWD_DIR=self.tmp, BULK_MIN_PEDIGREES=1,
                                        MAX_BULK_REQUESTS_PER_ACCOUNT=1, MAX_BULK_REQUESTS=2)
        self.limits.enable()
        self.held = []

    def tearDown(self):
        for f in self.held:
            f.close()
        self.limits.disable()
        shutil.rmtree(self.tmp)

    def hold(self, name):
        """
        Hold the lock on a slot file, as another worker process running a bulk request would.
        Locks from separate open() calls conflict even within one process.

        :param name: slot file name, e.g. 'bulk_0.lock'
        """
        f = open(os.path.join(slot_dir(), name), 'a')
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        self.held.append(f)

    def assert_free(self, name):
        """
        Assert that no one holds the lock on a slot file.

        :param name: slot file name, e.g. 'user_1_0.lock'
        """
        with open(os.path.join(slot_dir(), name), 'a') as f:
            try:
                fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                self.fail(f"slot {name} is still held")


class BulkSlotsTests(SlotsTestMixin):
    """ Tests for the BulkSlots class. """

    def test_is_bulk(self):
        """ Test that only requests with more than BULK_MIN_PEDIGREES pedigrees are bulk. """
        self.assertFalse(is_bulk(1))
        self.assertTrue(is_bulk(2))

    def test_one_per_account(self):
        """ Test that an account cannot hold two bulk slots, and can again once released. """
        slots = BulkSlots(1)
        with self.assertRaises(Throttled) as cm:
            BulkSlots(1)
        self.assertEqual(cm.exception.status_code, status.HTTP_429_TOO_MANY_REQUESTS)
        self.assertIn("already running", str(cm.exception.detail))
        slots.release()
        BulkSlots(1).release()

    def test_global_limit(self):
        """ Test that no more than MAX_BULK_REQUESTS bulk requests run, and that a refused
        account does not keep its account slot. """
        with BulkSlots(1), BulkSlots(2):
            with self.assertRaises(Throttled) as cm:
                BulkSlots(3)
            self.assertIn("busy", str(cm.exception.detail))
            self.assert_free("user_3_0.lock")
        BulkSlots(3).release()

    def test_context_manager_and_release(self):
        """ Test that leaving a with block, or calling release() twice, frees the slots. """
        with BulkSlots(1):
            pass
        self.assert_free("user_1_0.lock")
        self.assert_free("bulk_0.lock")
        slots = BulkSlots(1)
        slots.release()
        slots.release()
        self.assert_free("user_1_0.lock")


class BulkSlotsWebServiceTests(SlotsTestMixin):
    """ Tests for the slots and request limits in the BOADICEA web-service. """

    @classmethod
    def setUpClass(cls):
        """ Create a user, token and url. """
        super().setUpClass()
        cls.user = User.objects.create_user('slotuser', email='slotuser@test.com', password='testing')
        cls.user.user_permissions.add(Permission.objects.get(name='Can risk'))
        cls.token = Token.objects.create(user=cls.user)
        cls.url = reverse('bws')
        cls.drf_client = APIClient(enforce_csrf_checks=True)
        cls.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + cls.token.key)

    def post(self, path):
        """
        POST a pedigree file to the BOADICEA web-service.

        :param path: path of the pedigree file
        :return: the response
        """
        with open(path, "r") as pedigree_data:
            data = {'mut_freq': 'UK', 'cancer_rates': 'UK', 'pedigree_data': pedigree_data, 'user_id': 'test_XXX'}
            return self.drf_client.post(self.url, data, format='multipart', HTTP_ACCEPT="application/json")

    def test_bulk_refused_when_account_busy(self):
        """ Test that a second bulk request from an account gets a 429. """
        self.hold(f"user_{self.user.id}_0.lock")
        response = self.post(MULTI_FILE)
        self.assertEqual(response.status_code, status.HTTP_429_TOO_MANY_REQUESTS)
        self.assertIn("already running", json.loads(force_str(response.content))['detail'])

    def test_small_request_allowed_when_account_busy(self):
        """ Test that a single-pedigree request runs while the account has a bulk request running. """
        self.hold(f"user_{self.user.id}_0.lock")
        response = self.post(SINGLE_FILE)
        self.assertEqual(response.status_code, status.HTTP_200_OK)

    @override_settings(BULK_MIN_PEDIGREES=2)
    def test_request_at_threshold_not_bulk(self):
        """ Test that a request with BULK_MIN_PEDIGREES pedigrees does not need a slot. """
        self.hold(f"user_{self.user.id}_0.lock")
        response = self.post(MULTI_FILE)
        self.assertEqual(response.status_code, status.HTTP_200_OK)

    def test_global_limit(self):
        """ Test that a bulk request gets a 429 when all global bulk slots are taken,
        and runs once one is free. """
        self.hold("bulk_0.lock")
        self.hold("bulk_1.lock")
        response = self.post(MULTI_FILE)
        self.assertEqual(response.status_code, status.HTTP_429_TOO_MANY_REQUESTS)
        self.assertIn("busy", json.loads(force_str(response.content))['detail'])

        self.held.pop().close()     # free bulk_1
        response = self.post(MULTI_FILE)
        self.assertEqual(response.status_code, status.HTTP_200_OK)

    def test_slots_released_after_request(self):
        """ Test that the slots are free once a bulk request has finished. """
        response = self.post(MULTI_FILE)
        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assert_free(f"user_{self.user.id}_0.lock")
        self.assert_free("bulk_0.lock")

    def test_slots_released_after_validation_error(self):
        """ Test that the slots are freed when a bulk request fails with a 400. """
        with patch('bws.rest_api.Predictions', side_effect=ValidationError("test error")):
            response = self.post(MULTI_FILE)
        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assert_free(f"user_{self.user.id}_0.lock")
        self.assert_free("bulk_0.lock")

    def test_slots_released_after_unexpected_error(self):
        """ Test that the slots are freed when a bulk request fails with an unexpected error. """
        with patch('bws.rest_api.Predictions', side_effect=RuntimeError("test error")):
            with self.assertRaises(RuntimeError):
                self.post(MULTI_FILE)
        self.assert_free(f"user_{self.user.id}_0.lock")
        self.assert_free("bulk_0.lock")

    @override_settings(MAX_PEDIGREES_PER_REQUEST=1)
    def test_max_pedigrees_per_request(self):
        """ Test that a request with more than MAX_PEDIGREES_PER_REQUEST pedigrees gets a 400. """
        response = self.post(MULTI_FILE)
        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertIn("maximum per request", force_str(response.content))

    def test_unreadable_request_body(self):
        """ Test that a client disconnecting before its request is read gets a 400, not a 500. """
        with patch.object(Request, 'data', new_callable=PropertyMock, side_effect=UnreadablePostError("gone")):
            response = self.post(SINGLE_FILE)
        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)

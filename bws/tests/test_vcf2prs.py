"""
© 2023 University of Cambridge
SPDX-FileCopyrightText: 2023 University of Cambridge
SPDX-License-Identifier: GPL-3.0-or-later
"""

import json
import os
from io import BytesIO
from pathlib import Path

import pytest

from django.contrib.auth.models import User, Permission
from django.test.testcases import TestCase
from django.test.utils import override_settings
from django.urls import reverse
from django.utils.encoding import force_str
from rest_framework import status
from rest_framework.authtoken.models import Token
from rest_framework.test import APIClient
import vcf2prs
from vcf2prs.prs import Prs

from bws.vcf2prs_api import INVALID_VCF_MESSAGE


VCF_DIR = Path(__file__).parent / "data" / "vcf"
OC_PRS_REFERENCE_FILE = "OCAC_36_PRS-UKB_european.prs"


class Vcf2PrsWebServices(TestCase):
    ''' Test the VCF to PRS webservice '''

    @classmethod
    def setUpClass(cls):
        super(Vcf2PrsWebServices, cls).setUpClass()
        cls.drf_client = APIClient(enforce_csrf_checks=True)
        cls.user = User.objects.create_user('testuser', email='testuser@test.com',
                                            password='testing')
        # add user details
        # UserDetails.objects.create(user=cls.user, job_title=UserDetails.CGEN,
        #                            country='UK')
        cls.user.save()
        cls.user.user_permissions.add(Permission.objects.get(name='Commercial BC webservices'))
        cls.token = Token.objects.create(user=cls.user)
        cls.token.save()
        cls.url = reverse('prs')
        cls.moduledir = Path(vcf2prs.__file__).parent.parent

    def setUp(self):
        ''' Create a user and set up the test client. '''
        self.vcf_file = str(VCF_DIR / "sample_BCAC_313.vcf")
        self.vcf_data = open(self.vcf_file, "r")
        self.prs_reference_file = "BCAC_313_PRS.prs"
        self.prs_file_name = os.path.join(Vcf2PrsWebServices.moduledir, "PRSmodels_CanRisk", self.prs_reference_file)

    def tearDown(self):
        ''' Close VCF file '''
        self.vcf_data.close()

    @pytest.mark.req_WS_VALIDATION_210
    def test_prs(self):
        ''' Test POSTing to a vcf file to get a polygenic risk score. '''
        data = {'vcf_file': self.vcf_data, 'sample_name': 't0.5', 'bc_prs_reference_file': self.prs_reference_file}
        Vcf2PrsWebServices.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + Vcf2PrsWebServices.token.key)
        response = Vcf2PrsWebServices.drf_client.post(Vcf2PrsWebServices.url, data, format='multipart',
                                                  HTTP_ACCEPT="application/json")
        self.assertEqual(response.status_code, status.HTTP_200_OK)
        self.assertContains(response, "alpha")
        self.assertContains(response, "zscore")

    @pytest.mark.req_WS_VALIDATION_210
    def test_prs_v_direct(self):
        ''' Test POSTing to a vcf file to get a polygenic risk score and
        compare with the direct call to calculate a PRS. '''
        data = {'vcf_file': self.vcf_data, 'sample_name': 't0.9', 'bc_prs_reference_file': self.prs_reference_file}
        Vcf2PrsWebServices.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + Vcf2PrsWebServices.token.key)
        response = Vcf2PrsWebServices.drf_client.post(Vcf2PrsWebServices.url, data, format='multipart',
                                                  HTTP_ACCEPT="application/json")
        self.assertEqual(response.status_code, status.HTTP_200_OK)
        content = json.loads(force_str(response.content))

        prs = Prs(prs_file=self.prs_file_name)
        prs.calculate_prs_from_vcf(self.vcf_file, 't0.9')
        prs.calculate_z_from_raw(prs.raw_PRS)

        #prs = Prs(prs_file=self.prs_file_name, geno_file=self.vcf_file, sample='t0.9')
        #zscore = prs.z_Score
        self.assertEqual(prs.z_Score[0], content['breast_cancer_prs']['zscore'], 'web-service and direct calculation')

    def _post_vcf_file(self, vcf_file, **data):
        ''' POST a VCF file from disk with the given form data and return the response. '''
        with open(vcf_file, "r") as vcf_data:
            data['vcf_file'] = vcf_data
            Vcf2PrsWebServices.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + Vcf2PrsWebServices.token.key)
            return Vcf2PrsWebServices.drf_client.post(Vcf2PrsWebServices.url, data, format='multipart',
                                                      HTTP_ACCEPT="application/json")

    def _direct_zscore(self, prs_reference_file, vcf_file, sample):
        ''' Calculate the PRS z-score directly with vcf2prs. '''
        prs = Prs(prs_file=os.path.join(Vcf2PrsWebServices.moduledir, "PRSmodels_CanRisk", prs_reference_file))
        prs.calculate_prs_from_vcf(vcf_file, sample)
        prs.calculate_z_from_raw(prs.raw_PRS)
        return prs.z_Score[0]

    @pytest.mark.req_WS_VALIDATION_210
    def test_prs_ovarian_v_direct(self):
        ''' Test POSTing a valid ovarian VCF file and compare with the direct PRS calculation. '''
        oc_vcf_file = str(VCF_DIR / "sample_OCAC_36.vcf")
        response = self._post_vcf_file(oc_vcf_file, sample_name='t0.9', oc_prs_reference_file=OC_PRS_REFERENCE_FILE)
        self.assertEqual(response.status_code, status.HTTP_200_OK)
        content = json.loads(force_str(response.content))
        self.assertNotIn('breast_cancer_prs', content)
        self.assertEqual(self._direct_zscore(OC_PRS_REFERENCE_FILE, oc_vcf_file, 't0.9'),
                         content['ovarian_cancer_prs']['zscore'], 'web-service and direct calculation')

    @pytest.mark.req_WS_VALIDATION_210
    def test_prs_breast_vcf_variants(self):
        ''' Test POSTing the dosages-only, genotypes-only and single-sample breast VCF files
        and compare each with the direct PRS calculation. '''
        for vcf_name in ("sample_BCAC_313_dosages.vcf", "sample_BCAC_313_genotypes.vcf",
                         "sample_BCAC_313_single.vcf"):
            with self.subTest(vcf=vcf_name):
                vcf_file = str(VCF_DIR / vcf_name)
                response = self._post_vcf_file(vcf_file, sample_name='Mod',
                                               bc_prs_reference_file=self.prs_reference_file)
                self.assertEqual(response.status_code, status.HTTP_200_OK)
                content = json.loads(force_str(response.content))
                self.assertEqual(self._direct_zscore(self.prs_reference_file, vcf_file, 'Mod'),
                                 content['breast_cancer_prs']['zscore'], 'web-service and direct calculation')

    @pytest.mark.req_WS_VALIDATION_211
    def test_prs_missing_variants(self):
        ''' Test POSTing a breast VCF file with an ovarian reference file returns 406
        as the ovarian PRS variants are not in the genotype file. '''
        response = self._post_vcf_file(self.vcf_file, sample_name='t0.5',
                                       bc_prs_reference_file=self.prs_reference_file,
                                       oc_prs_reference_file=OC_PRS_REFERENCE_FILE)
        self.assertEqual(response.status_code, status.HTTP_406_NOT_ACCEPTABLE)
        self.assertIn('was not found in the genotype file', response.data['error'])

    @pytest.mark.req_WS_VALIDATION_211
    def test_prs_err(self):
        ''' Test POSTing to the 400 returned without the vcf specified. '''
        data = {'sample_name': 'SampleA'}
        Vcf2PrsWebServices.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + Vcf2PrsWebServices.token.key)
        response = Vcf2PrsWebServices.drf_client.post(Vcf2PrsWebServices.url, data, format='multipart',
                                                  HTTP_ACCEPT="application/json")
        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)
        self.assertEqual(response.data['vcf_file'][0], 'No file was submitted.')

    @pytest.mark.req_WS_VALIDATION_212
    @override_settings(DATA_UPLOAD_MAX_MEMORY_SIZE=1)
    def test_prs_upload_limit(self):
        ''' Test POSTing to a vcf file that is too large. '''
        data = {'vcf_file': self.vcf_data, 'sample_name': 'SampleA'}
        Vcf2PrsWebServices.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + Vcf2PrsWebServices.token.key)
        response = Vcf2PrsWebServices.drf_client.post(Vcf2PrsWebServices.url, data, format='multipart',
                                                  HTTP_ACCEPT="application/json")
        self.assertEqual(response.status_code, status.HTTP_400_BAD_REQUEST)

    @pytest.mark.req_WS_VALIDATION_211
    def test_prs_invalid_sample_name(self):
        ''' Test POSTing to a vcf file with an invalid sample name. '''
        data = {'vcf_file': self.vcf_data, 'sample_name': 'invalid_sample',
                'bc_prs_reference_file': self.prs_reference_file}
        Vcf2PrsWebServices.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + Vcf2PrsWebServices.token.key)
        response = Vcf2PrsWebServices.drf_client.post(Vcf2PrsWebServices.url, data, format='multipart',
                                                  HTTP_ACCEPT="application/json")
        self.assertEqual(response.status_code, status.HTTP_406_NOT_ACCEPTABLE)
        self.assertIn('notin the genotype file', response.data['error'])
        self.assertIn('t0.5', response.data['samples'])

    @pytest.mark.req_WS_VALIDATION_211
    def test_prs_missing_sample_name(self):
        ''' Test POSTing to a multi-sample vcf file without selecting a sample name. '''
        data = {'vcf_file': self.vcf_data, 'bc_prs_reference_file': self.prs_reference_file}
        Vcf2PrsWebServices.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + Vcf2PrsWebServices.token.key)
        response = Vcf2PrsWebServices.drf_client.post(Vcf2PrsWebServices.url, data, format='multipart',
                                                  HTTP_ACCEPT="application/json")
        self.assertEqual(response.status_code, status.HTTP_406_NOT_ACCEPTABLE)
        self.assertEqual(response.data['error'], 'Please select a sample name to use')
        self.assertIn('t0.5', response.data['samples'])

    @pytest.mark.req_WS_VALIDATION_211
    def test_prs_corrupted_vcf(self):
        ''' Test POSTing a corrupted VCF file returns an error with no sample list. '''
        corrupted_file = BytesIO(b'not a valid vcf file\n')
        corrupted_file.name = 'corrupted.vcf'
        data = {'vcf_file': corrupted_file, 'bc_prs_reference_file': self.prs_reference_file}
        Vcf2PrsWebServices.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + Vcf2PrsWebServices.token.key)
        response = Vcf2PrsWebServices.drf_client.post(Vcf2PrsWebServices.url, data, format='multipart',
                                                  HTTP_ACCEPT="application/json")
        self.assertEqual(response.status_code, status.HTTP_406_NOT_ACCEPTABLE)
        self.assertIn('No samples found in the genotype file.', response.data['error'])
        self.assertIn(response.data.get('samples'), (None, []))

    def _post_vcf_bytes(self, content):
        ''' POST raw bytes as the VCF file and return the response. '''
        vcf_file = BytesIO(content)
        vcf_file.name = 'invalid.vcf'
        data = {'vcf_file': vcf_file, 'sample_name': 'SampleA',
                'bc_prs_reference_file': self.prs_reference_file}
        Vcf2PrsWebServices.drf_client.credentials(HTTP_AUTHORIZATION='Token ' + Vcf2PrsWebServices.token.key)
        return Vcf2PrsWebServices.drf_client.post(Vcf2PrsWebServices.url, data, format='multipart',
                                                  HTTP_ACCEPT="application/json")

    @pytest.mark.req_WS_VALIDATION_211
    def test_prs_non_numeric_position(self):
        ''' Test POSTing a VCF with a non-numeric POS column returns 406 rather than a 500. '''
        response = self._post_vcf_bytes(
            b'##fileformat=VCFv4.1\n'
            b'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSampleA\n'
            b'1\tMaskiert\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n')
        self.assertEqual(response.status_code, status.HTTP_406_NOT_ACCEPTABLE)
        self.assertEqual(response.data['error'], INVALID_VCF_MESSAGE)

    @pytest.mark.req_WS_VALIDATION_211
    def test_prs_non_utf8_file(self):
        ''' Test POSTing a binary (e.g. gzipped) VCF returns 406 rather than a 500. '''
        response = self._post_vcf_bytes(b'\x1f\x8b\x08\x00\xff\xfe\xfd' * 10)
        self.assertEqual(response.status_code, status.HTTP_406_NOT_ACCEPTABLE)
        self.assertEqual(response.data['error'], INVALID_VCF_MESSAGE)

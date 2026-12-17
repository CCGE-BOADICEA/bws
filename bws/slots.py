"""
Concurrency slots for bulk (multi-pedigree) model calculations.

A bulk request runs all of its pedigrees in one gunicorn worker and can keep
it busy for many minutes. To stop one account, or several bulk users together,
from occupying every worker, a bulk request must hold:

1. one of the account's slots (settings.MAX_BULK_REQUESTS_PER_ACCOUNT), and
2. one of the global bulk slots (settings.MAX_BULK_REQUESTS), which is set
   below the number of calculation workers so some always remain free for
   single-pedigree requests.

A slot is an exclusive, non-blocking ``flock`` on a file in
``CWD_DIR/canrisk_slots``. The kernel releases the lock when the file is
closed or the process exits (including a worker killed by a timeout), so a
slot cannot be left held and no clean-up is needed. All gunicorn processes in
the container share the same files.

© 2026 University of Cambridge
SPDX-FileCopyrightText: 2026 University of Cambridge
SPDX-License-Identifier: GPL-3.0-or-later
"""
import fcntl
import logging
import os

from django.conf import settings
from django.utils.translation import gettext_lazy as _
from rest_framework.exceptions import Throttled

logger = logging.getLogger(__name__)

# defaults used if the settings are not defined (e.g. an older deployed settings.py)
DEFAULT_BULK_MIN_PEDIGREES = 10
DEFAULT_MAX_BULK_REQUESTS_PER_ACCOUNT = 1
DEFAULT_MAX_BULK_REQUESTS = 4


def is_bulk(npedigrees):
    """
    Return True if a request with this number of pedigrees needs bulk slots.

    :param npedigrees: number of pedigrees in the request
    :return: True if npedigrees is above settings.BULK_MIN_PEDIGREES
    """
    return npedigrees > getattr(settings, 'BULK_MIN_PEDIGREES', DEFAULT_BULK_MIN_PEDIGREES)


def slot_dir():
    """
    Return the directory holding the slot lock files, creating it if needed.

    :return: path of the slot directory
    """
    path = os.path.join(settings.CWD_DIR, 'canrisk_slots')
    os.makedirs(path, exist_ok=True)
    return path


def _try_lock(path):
    """
    Try to take an exclusive lock on a file without waiting.

    :param path: path of the lock file (created if it does not exist)
    :return: the open file holding the lock, or None if another process holds it
    """
    f = open(path, 'a')
    try:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return f
    except BlockingIOError:
        f.close()
        return None


def _take_one(prefix, count):
    """
    Take the first free slot from a numbered set of lock files.

    :param prefix: lock file name prefix, e.g. 'bulk' or 'user_42'
    :param count: number of slots in the set
    :return: the open file holding the slot, or None if all are taken
    """
    sdir = slot_dir()
    for i in range(count):
        f = _try_lock(os.path.join(sdir, f"{prefix}_{i}.lock"))
        if f is not None:
            return f
    return None


class BulkSlots():
    """
    Hold an account slot and a global bulk slot for one bulk request.

    The slots are taken when the object is created and freed by release() or
    on leaving a ``with`` block.

    :param user_id: id of the account making the request
    :raises Throttled: (HTTP 429) if the account or the service has no free slot

    Example::

        slots = BulkSlots(request.user.id)
        try:
            ...  # run the calculations
        finally:
            slots.release()
    """

    def __init__(self, user_id):
        self._files = []
        per_account = getattr(settings, 'MAX_BULK_REQUESTS_PER_ACCOUNT', DEFAULT_MAX_BULK_REQUESTS_PER_ACCOUNT)
        f = _take_one(f"user_{user_id}", per_account)
        if f is None:
            logger.warning("Request throttled (BulkAccountSlot); USER ID: %s", user_id)
            raise Throttled(detail=_("A batch calculation is already running for this account. "
                                     "Please wait for it to finish."))
        self._files.append(f)

        f = _take_one("bulk", getattr(settings, 'MAX_BULK_REQUESTS', DEFAULT_MAX_BULK_REQUESTS))
        if f is None:
            self.release()
            logger.warning("Request throttled (BulkGlobalSlot); USER ID: %s", user_id)
            raise Throttled(detail=_("The service is busy with other batch calculations. "
                                     "Please try again in a few minutes."))
        self._files.append(f)

    def release(self):
        """ Free the slots held (closing a file releases its lock). Safe to call more than once. """
        for f in self._files:
            f.close()
        self._files = []

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.release()
        return False

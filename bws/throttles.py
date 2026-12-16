"""
Throttles to limit the rate of API calls.

© 2023 University of Cambridge
SPDX-FileCopyrightText: 2023 University of Cambridge
SPDX-License-Identifier: GPL-3.0-or-later
"""
import logging
from django.http import UnreadablePostError
from rest_framework.throttling import UserRateThrottle, SimpleRateThrottle

logger = logging.getLogger(__name__)


class LogThrottleMixin():
    """ Add logging for occasions when throttle stops request. """

    def allow_request(self, request, view):
        """ Implement the check to see if the request should be throttled. """
        success = super(LogThrottleMixin, self).allow_request(request, view)
        if not success:
            return self.throttle_fail(request.user)
        return success

    def throttle_fail(self, user):
        """
        Called when a request to the API has failed due to throttling.
        Only the user id is logged (not the username) in line with the privacy policy.

        :param user: the Django user (or AnonymousUser) making the request
        :return: False, to indicate the request is not allowed
        """
        user_id = user.pk if user.is_authenticated else "anonymous"
        logger.warning("Request throttled (%s); USER ID: %s", self.__class__.__name__, user_id)
        return False


class BurstRateThrottle(LogThrottleMixin, UserRateThrottle):
    """ Throttle short burst of requests from a user. """
    scope = 'burst'


class SustainedRateThrottle(LogThrottleMixin, UserRateThrottle):
    """ Throttle sustained requests from a user. """
    scope = 'sustained'


class EndUserIDRateThrottle(LogThrottleMixin, SimpleRateThrottle):
    """
    Limits the rate of API calls that may be made by a given end user.
    The end user id plus the user will be used as a unique cache key.
    """
    scope = 'enduser_burst'

    def get_cache_key(self, request, view):
        if request.user.is_authenticated:
            ident = str(request.user.pk)
        else:
            ident = str(self.get_ident(request))

        try:
            ident = ident+"$"+request.data.get('user_id')
            return self.cache_format % {
                'scope': self.scope,
                'ident': ident
            }
        except TypeError:
            return None
        except UnreadablePostError:
            # the client disconnected before its request body was read; the view then
            # sees empty data and returns a 400 rather than a 500 being logged
            logger.info("Request body unreadable (client disconnected); USER ID: %s", request.user.pk)
            return None

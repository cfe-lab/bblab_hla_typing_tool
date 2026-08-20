# from django.backends.base import SessionBase
from django.contrib.sessions.models import Session
from django.shortcuts import render
from rest_framework import mixins, permissions, viewsets
from rest_framework.decorators import action
from rest_framework.request import Request
from rest_framework.views import APIView

from .models import Run
from .serializers import RunSerializer


# The "session_key" field of request.session should be set in the
# initial view that creates the page.  This will then get carried around
# with all subsequent requests (e.g. API calls).
class SessionPermission(permissions.BasePermission):
    """
    Determines whether the requesting session can access a view.
    """

    def has_object_permission(
        self,
        request: Request,
        view: APIView,
        obj: Run,
    ):
        requesting_session: Session = Session.get(request.session["session_key"])
        if obj.session == requesting_session:
            return True
        return False


class RunViewSet(
    mixins.CreateModelMixin,
    mixins.RetrieveModelMixin,
    mixins.UpdateModelMixin,
    viewsets.GenericViewSet,
):
    serializer_class = RunSerializer
    queryset = Run.objects.prefetch_related(
        "interpretations",
        "interpretations__matching_allele_pairs",
        "unmatched_exon2s",
        "unmatched_exon3s",
        "bad_length_samples",
        "samples_with_invalid_bases",
    )
    permission_classes = [SessionPermission]
    lookup_field = "session"

    def perform_create(self, serializer):
        serializer.save(session=Session.get(self.request.session["session_key"]))

    @action(detail=True)
    def get_csv(self, request, session=None):
        run: Run = self.get_object()  # FIXME continue from here

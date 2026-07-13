from django.shortcuts import render
from rest_framework import mixins, viewsets

from .models import Run
from .serializers import RunSerializer


class RunViewSet(
    mixins.CreateModelMixin,
    mixins.RetrieveModelMixin,
    mixins.UpdateModelMixin,
    viewsets.GenericViewSet,
):
    serializer_class = RunSerializer
    queryset = Run.objects.prefetch_related("interpretations", "interpretations__")

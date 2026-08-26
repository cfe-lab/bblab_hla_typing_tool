from django.urls import include, path
from rest_framework import routers

from . import views

router = routers.SimpleRouter()
router.register(r"runs", views.RunViewSet)


urlpatterns = [
    path("", views.index, name="index"),
    path("", include(router.urls)),
]

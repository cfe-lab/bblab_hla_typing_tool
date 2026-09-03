from django.urls import re_path

from . import consumers

websocket_urlpatterns = [
    re_path("ws/hla/$", consumers.HLAToolConsumer.as_asgi()),
]

"""
ASGI config for our development project.

It exposes the ASGI callable as a module-level variable named ``application``.

For more information on this file, see
https://docs.djangoproject.com/en/5.2/howto/deployment/asgi/
"""

import os

# FIXME do we need this or can we just use SessionMiddlewareStack?
from channels.auth import AuthMiddlewareStack
from channels.routing import ChannelNameRouter, ProtocolTypeRouter, URLRouter
from channels.security.websocket import AllowedHostsOriginValidator
from django.core.asgi import get_asgi_application

os.environ.setdefault("DJANGO_SETTINGS_MODULE", "development_project.settings")
# As per the tutorial:
# https://channels.readthedocs.io/en/latest/tutorial/part_2.html
# we initialize the Django ASGI application early to ensure the AppRegistry
# is populated before importing code that may import ORM models.
django_asgi_app = get_asgi_application()

from django_bblab_hla_typing_tool.consumers import HLAToolWorkerConsumer  # noqa: E402
from django_bblab_hla_typing_tool.routing import websocket_urlpatterns  # noqa: E402

application = ProtocolTypeRouter(
    {
        "http": django_asgi_app(),
        "websocket": AllowedHostsOriginValidator(
            AuthMiddlewareStack(URLRouter(websocket_urlpatterns))
        ),
        "channel": ChannelNameRouter({"hla_worker": HLAToolWorkerConsumer.as_asgi()}),
    }
)

import os

from .settings import *

# DATABASES = {
#     "default": {
#         "ENGINE": "django.db.backends.sqlite3",
#         "NAME": BASE_DIR / "db.sqlite3",
#     }
# }
# FIXME this is absolutely a bad idea
DATABASES = {
    "default": {
        "ENGINE": "django.db.backends.mysql",
        "NAME": os.environ.get("BBLAB_DB_NAME", "bblab_django"),
        "USER": "root",
        "PASSWORD": "bblab_db_root_password",
        "HOST": os.environ.get("BBLAB_DB_HOST", "db"),
        "PORT": "",
    }
}

# For testing, we can just run redis in the devcontainer:
CHANNEL_LAYERS = {
    "default": {
        "BACKEND": "channels_redis.core.RedisChannelLayer",
        "CONFIG": {
            "hosts": [("localhost", 6379)],
        },
    }
}

# For a typical devcontainer, we just write media files into the working
# directory:
MEDIA_ROOT = "/workspaces/bblab_hla_typing_tool/basic_project/media"

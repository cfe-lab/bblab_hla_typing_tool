import os

from .settings import *

DATABASES = {
    "default": {
        "ENGINE": "django.db.backends.sqlite3",
        "NAME": BASE_DIR / "db.sqlite3",
    }
}
# FIXME for this to work, you must grant some perms to the DB user, e.g. run
# GRANT ALL PRIVILEGES ON `test\_bblab\_django`.* TO `django_user`@`%`
# in a mariadb client as root.
# DATABASES = {
#     "default": {
#         "ENGINE": "django.db.backends.mysql",
#         "NAME": os.environ.get("BBLAB_DB_NAME", "bblab_django"),
#         "USER": "django_user",
#         "PASSWORD": "db_user_password",
#         "HOST": os.environ.get("BBLAB_DB_HOST", "db"),
#         "PORT": "",
#     }
# }

# By default there will be a redis server running with a real worker listening
# to it; for testing, we need to use a different redis server so that the real
# worker doesn't "intercept" our tests!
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

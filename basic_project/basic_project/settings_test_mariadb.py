from .settings import *

# To run tests using mariadb, you must grant some perms to the DB user.  For
# example, if your database is named "bblab_django" and your DB username is
# "django_user", run

# GRANT ALL PRIVILEGES ON `test\_bblab\_django`.* TO `django_user`@`%`

# in a mariadb client as root.  For most development, you can just test against
# sqlite using `settings_test` rather than these settings.

# FIXME this is just CI testing
DATABASES = {
    "default": {
        "ENGINE": "django.db.backends.mysql",
        "NAME": "bblab_django",
        "USER": "root",
        "PASSWORD": "bblab_db_root_password",
        "HOST": "db",
        "PORT": "",
    }
}

# By default there will be a redis server running with a real worker listening
# to it; for testing, we need to use a different redis server so that the real
# worker doesn't "intercept" our tests!  Open a shell in the devcontainer (if
# you're not using devcontainers, do this in the webserver container) and run
# "redis-server".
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

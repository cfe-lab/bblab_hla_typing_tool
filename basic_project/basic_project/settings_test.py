import os

from .settings_test_mariadb import *

# It's still a good idea to run tests against mariadb before making release
# candidates (or even just normally), but for typical development this might
# be easier to set up.
DATABASES = {
    "default": {
        "ENGINE": "django.db.backends.sqlite3",
        "NAME": BASE_DIR / "db.sqlite3",
    }
}

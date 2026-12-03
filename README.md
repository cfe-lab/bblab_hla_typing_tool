# bblab_hla_typing_tool

Django app that implements the Brockman-Brumme Lab's HLA typing tool.

This is a web-based tool for analyzing HLA-A, -B, and -C sequences.  Users can
enter HLA sequences either directly on the page or by uploading FASTA files
and perform HLA typing using the BC-CfE's typing algorithm.  Results are
displayed on the page as well as provided as a downloadable CSV when processing
is finished.

Unlike past versions of this tool, the tool may now be used simultaneously by
several users without their results interfering with each other.

## Installation

This tool is written as a [reusable Django app][reusable_app], and is meant to
be installed as a Python package (e.g. using `pip` or `uv`) on the server
running your Django "project".

[reusable_app]: https://docs.djangoproject.com/en/6.1/intro/reusable-apps/

The basic steps of installing this app on your server are as follows.  These
steps generally follow the Django Channels [Installation][dc_installation] and
[Deploying][dc_deploying] instructions, but unlike in the instructions, the app
is treated as an installed package and not as code that lives in your project.

[dc_installation]: https://channels.readthedocs.io/en/latest/installation.html
[dc_deploying]: https://channels.readthedocs.io/en/latest/deploying.html

1. Install the package into the Python environment of your server, e.g. using
`pip` or `uv`.  For example, using `uv`:
```
uv add git+https://github.com/cfe-lab/bblab_hla_typing_tool.git --tag [desired version]
```

2. Update your server's `settings.py` file to "install" the app as well as some
of its dependencies.  For example, in the bblab server, make sure the
`INSTALLED_APPS` setting includes the following:

```
INSTALLED_APPS = [
    "daphne",  # must go first
    "channels",
    "rest_framework",
    "django_bblab_hla_typing_tool.apps.BblabHlaTypingToolConfig",
    "django.contrib.admin",
    "django.contrib.auth",
    "django.contrib.contenttypes",
    "django.contrib.sessions",
    "django.contrib.messages",
    "django.contrib.staticfiles",
    ...  # other apps you might have installed
]
```

A brief description of how some of these are used:

* `channels` is Django Channels and `rest_framework` is the Django Rest
Framework.  The tool uses these to communicate with the server, and to run a
"worker" process that does the calculations.  `daphne` is the
ASGI server recommended by Django Channels.
* `django_bblab_hla_typing_tool.apps.BblabHlaTypingToolConfig` is this app.
* `django.contrib.admin` is the Django administration app, which this app
uses to enable administrators to add/delete HLA allele lists, which users choose
from a dropdown menu for their analyses.
* `django.contrib.auth`: while users do not need to authenticate to use the
tool, the authentication functionality is still required for the admin page.
* `django.contrib.sessions`: users of the site are isolated from each other
using their browser sessions.
* The other modules here are pretty typical of many Django apps and are likely
already installed on your server.

3. Still in your `settings.py`, make sure that your `MIDDLEWARE` setting
contains both `django.contrib.sessions.middleware.SessionMiddleware` and
`django.contrib.auth.middleware.AuthenticationMiddleware`.  These are used by
Django for its sessions and authentication functionality.  (These will also
likely already be included in your server's `MIDDLEWARE` setting.)

4. If it isn't there already, add an `asgi.py` file to your project.  A basic
example is provided [in this repo](/basic_project/basic_project/asgi.py), which
you can modify for your project.

5. With that done, you must now add an `ASGI_APPLICATION` setting to your
project's settings as well.  For example, for the bblab server, add

```
ASGI_APPLICATION = "bblab_site.asgi.application"
```

to `settings.py.

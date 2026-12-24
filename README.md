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

These instructions assume that your server is deployed using Docker compose.

### Source changes in your project

#### Install the Python package

Install the package into the Python environment of your server, e.g. using
`pip` or `uv`.  For example, using `uv`:
```
uv add git+https://github.com/cfe-lab/bblab_hla_typing_tool.git --tag [desired version]
```

#### Update your project's `settings.py`

Update your project's `settings.py` file to "install" the app as well as some
of its dependencies.

##### `INSTALLED_APPS`

Make sure the `INSTALLED_APPS` setting includes the following:

```python
INSTALLED_APPS = [
    "daphne",  # must go first
    "channels",
    "rest_framework",
    "django_bblab_hla_typing_tool.apps.BblabHlaTypingToolConfig",
    # These are probably already here, but make sure:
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
* The other modules here are typically required by Django projects and are
likely already installed on yours.

##### `MIDDLEWARE`

Still in your `settings.py`, make sure that your `MIDDLEWARE` setting
contains both `django.contrib.sessions.middleware.SessionMiddleware` and
`django.contrib.auth.middleware.AuthenticationMiddleware`.  (These are likely
already there.)  These are used by Django for its sessions and authentication
functionality.

##### `CHANNEL_LAYERS`

FIXME fill this in

#### Add an `asgi.py` file and point your settings at it

If it isn't there already, add an `asgi.py` file to your project.  A basic
example is provided [in this repo](/basic_project/basic_project/asgi.py), which
you can modify for your project.  This defines the ASGI "configuration" that
represents your project, and is used by `daphne` to know what to serve.

With that done, you must now add an `ASGI_APPLICATION` setting to your
project's settings as well.  For example, for the bblab server, add `asgi.py`
to the `bblab_site` directory (i.e. the directory that contains `settings.py`)
and add:

```python
ASGI_APPLICATION = "bblab_site.asgi.application"
```

to `settings.py`.

### Docker compose configuration

#### Configure support services

Configure your Docker compose to include a Redis service named `redis` and
a MariaDB service named `db` if these do not already exist.  Examples
of such a configuration may be found in [compose.yaml](compose.yaml);
copy and modify the `redis` and `db` services as appropriate for your system.
Note the environment variables and bind mounts that you'll have to set up, as
some of these will be required for the Django project as well as for the
worker service defined in the next step.

#### Configure a worker service

Set up at least one "worker" in your Docker compose configuration.  This is
the process that performs the HLA interpretations: when a new analysis is
started, the webserver will signal the worker, which then picks up the task and
communicates its progress back to the webserver.  Download a Docker image
from our internal Docker repository if possible, or build one using the
Dockerfile in this repo.  Copy/mimic the config from
[compose.yaml](compose.yaml) for this, noting the bind mounts and variables
that are required.  This worker needs the same database configuration and media
directory as your webserver, so ensure that the environment variables and bind
mounts are set up accordingly.

#### Configure an ASGI server

Add another service to your Docker compose to run the ASGI server.  Typically
this will be `daphne`, the ASGI server recommended by Django Channels.  This
server is production-ready and you could use it to serve the entire project, but
if you already have a server such as Apache or nginx configured, you can
leave them in place and configure them to act as a reverse proxy that forwards
websocket connections to the ASGI server.

An example of configuring Apache:
[Django Channels Deployment with Docker & Apache][apache_channels]

An example of configuring nginx:
[Django Channels "Deploying" documentation example][nginx_channels]

[apache_channels]: https://tech-mentors.net/en/blog/django-channels-docker-apache/
[nginx_channels]: https://channels.readthedocs.io/en/latest/deploying.html#nginx-supervisor-ubuntu

### First tasks when spinning up

#### Prepare the database

Start (or restart) the webserver and bring up any other new services you
created in steps 6 and 7.  Once the webserver is running, `docker exec` into
the webserver container, and in your project directory, run the management
command `migrate`.  For example, in the bblab server, navigate to
`/opt/bblab_site` and run:

```bash
/opt/bblab_site$ uv run manage.py migrate
```

#### Create an admin user

This prepares the database for this app.  Then, create a superuser for your
project if you don't already have one.  To do this, run the management command
`createsuperuser` and follow the prompts.  For example, in the bblab server,
in the same directory as above:

```bash
/opt/bblab_site$ uv run manage.py createsuperuser
```

Still in this shell, create at least one HLA allele list by using the
[`update_alleles`][update_alleles_script] script provided by the HLA algorithm
module.  This script pulls the HLA allele list from the
[ANHIG IMGTHLA repository][anhig]
repository and turns it into a YAML config file for the HLA algorithm.  For
example, in the bblab server, if you want to download v3.66.0 of the alleles,
you would run
```bash
/opt/bblab_site$ uv run update_alleles v3.66.0-alpha
```
(Note that we give it the Git *tag* name rather than the release name.)  This
produces a YAML file called `hla_standards.yaml`; keep this file for the
next step.

[update_alleles_script]: https://github.com/cfe-lab/hla_algorithm/blob/main/src/hla_algorithm/update_alleles.py
[anhig]: https://github.com/ANHIG/IMGTHLA

In a browser, navigate to `[your project]/admin` and log in as the
superuser created in the previous step.  Add the HLA allele list you created in
the previous step by clicking the "Add" link next to "Hla allele lists" in
the "BBLAB_HLA_TYPING_TOOL" section.  Upload the file and give this list a name;
this is the name that will appear to users when choosing an allele list to use.

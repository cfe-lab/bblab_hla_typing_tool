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

6. Configure your Docker compose to include a Redis service named `redis` and
a MariaDB service named `db` if these do not already exist.  Examples
of such a configuration may be found in [compose.yaml](compose.yaml);
copy and modify the `redis` and `db` services as appropriate for your system.
Note the environment variables and bind mounts that you'll have to set up.

7. Set up at least one "worker" in your Docker compose configuration.  This is
the process that performs the HLA interpretations.  Download a Docker image
from our internal Docker repository if possible, or build one using the
Dockerfile in this repo.  Copy/mimic the config from [compose.yaml](compose.yaml)
for this, noting the bind mounts and variables that are required.  This is
a separate Django process from your webserver that uses the same database and
media directory, so those must be set up as they are for your webserver.

8. Add another service to your Docker compose to run the ASGI server.  Typically
this will be `daphne`, the ASGI server recommended by Django Channels.  This
server is production-ready and you could use it to serve the entire project, but
if you already have a server such as Apache or nginx configured, you can
leave them in place and configure them to act as a reverse proxy that forwards
websocket connections to the ASGI server.

9. Start (or restart) the webserver.

10. Once the webserver is running, `docker exec` into the webserver container,
and in your project directory, run the management command `migrate`.  This
prepares the database for this app.  While you're still in this shell...

11. Create a superuser for your project if you don't already have one.  To do
this, run the management command `createsuperuser` and follow the prompts.
Again, while still in this shell...

12. Create at least one HLA allele list by using the
[`update_alleles`][update_alleles_script] script in the HLA algorithm code.
This script pulls the HLA allele list from the [ANHIG IMGTHLA repository][anhig]
repository and turns it into a YAML config file for the HLA algorithm.  For
example, assuming your webserver uses `uv` to manage the Django project's Python
environment, and you want to run:
```
uv run update_alleles [Git tag of the version you want]
```
This produces a YAML file called `hla_standards.yaml`; keep this file for the
next step.

[update_alleles_script]: https://github.com/cfe-lab/hla_algorithm/blob/main/src/hla_algorithm/update_alleles.py
[anhig]: https://github.com/ANHIG/IMGTHLA

12. In a browser, navigate to `[your project]/admin` and log in as the
superuser created in the previous step.  Add the HLA allele list you created in
the previous step by clicking the "Add" link next to "Hla allele lists" in
the "BBLAB_HLA_TYPING_TOOL" section.  Upload the file and give this list a name;
this is the name that will appear to users when choosing an allele list to use.

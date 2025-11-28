.. meta::
   :description lang=en: The Met Office's common Fortran template repository
   :keywords: Fortran, documentation, github template
   :property=og:locale: en_GB

Building Documentation for your Project
===================================================

Sphinx Docs
------------

These docs are built using the `Sphinx`_ document generator.
The source files are stored in the `GitHub repos`_ ``/docs`` directory.
This directory contains:

- ``_static`` contains light and dark versions of the Met Office logo for the `PyData Sphinx Theme`_ 
  these docs use.
- ``_templates`` contains custom code for your docs. Inside this directory you will find 
  the ``accessibility.html`` file which contains code to add a link to the docs
  accessibility statement to the footer of each page.
- ``user_guide`` and ``_more_info`` contain the main documentation files.

and the files,

- ``conf.py`` configuration for the docs.
- ``index.rst`` the main homepage for the docs.
- ``accessibility.md`` the docs accessibility statement.
- ``copyright.md`` the docs copyright statement.
- ``Makefile`` and ``make.bat``, used to generate the docs! Do NOT alter.

Those who have used `Sphinx`_ before will notice that some of these are Markdown,
``.md`` files. Sphinx docs are normally written in 
`reStructuredText <https://www.sphinx-doc.org/en/master/usage/restructuredtext/basics.html>`_.
These docs use the Python package `MyST parser`_ to allow the use of ``.md`` files and
syntax in our Sphinx docs alongside reStructuredText, ``.rst`` files and syntax.

Accessibility Considerations
-------------------------------

#. Get the basics right: Ensure you are adding alt-text to images, using captions,
   verbose links etc.
#. Use an accessible theme; these docs use the `PyData Sphinx Theme`_ which has
   better colour contrast than other themes such as Read the Docs.
#. Write your accessibility statement. These docs add a link to an accessibility statement
   contained in ``accessibility.md`` to each page's footer. A link to guidance on how
   to write a statement is in the ``accessibility.md`` file. You can view an example on
   the main `Met Office website <https://www.metoffice.gov.uk/about-us/website/accessibility>`_.
#. Define the language in your `conf.py` file ie. ``language = "en-GB"``. This has been
   defined for you already so there is no need to modify the entry.
#. Add metadata to each page. Use the ``.. meta::`` directive to describe the pages
   contents for each file. This template has metadata examples in both the ``.rst`` and ``.md`` files
   which you can follow.
#. Add a sitemap. These tell search engines and assistive technology where the common-fortran-template
   on your site is. If you are hosting your docs via Read the Docs then this is generated
   for you. Otherwise you should generate one yourself using `sphinx-sitemap <https://pypi.org/project/sphinx-sitemap/>`_.
#. Have a light and dark theme logo version if your current logo doesn't work well
   in a non-light theme. Using the PyData Sphinx theme these logo variants are defined
   in the ``conf.py`` file and stored in ``_static``.

Building the Docs
------------------

Testing Locally
^^^^^^^^^^^^^^^^

Ensure you have the correct packages installed. The requirements file, ``docs-requirements.txt``,
can be used to install the packages into a Python virtual environment as follows:

.. code-block:: shell

   python3 -m venv .venv --clear
   source .venv/bin/activate
   pip3 install -r docs-requirements.txt

To build the documentation:

.. code-block:: shell

   cd docs
   make html

To view the docs:

.. code-block:: shell

   cd _build/html/
   python3 -m http.server

Deploying via GitHub Pages
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The GitHub workflow ``publish_docs.yml`` is provided to build and publish the
docs on GitHub pages. Follow the instructions from git on `configuring a publishing
source <https://docs.github.com/en/pages/getting-started-with-github-pages/configuring-a-publishing-source-for-your-github-pages-site>`_
for your docs, setting the ``Source`` to ``GitHub Actions``.

On the same settings page as these options; you can alter who can view your docs by
setting the visibility to either **private** or **public**.

The workflow is set up to automatically deploy the docs when a pull-request is 
merged into main.

A separate workflow ``docs_build_check.yml`` runs when a pull-request is openend
to check that the docs build and links aren't broken.

.. _Sphinx: https://www.sphinx-doc.org/en/master/
.. _GitHub repos: https://github.com/MetOffice/common-fortran-template/
.. _PyData Sphinx Theme: https://pydata-sphinx-theme.readthedocs.io/en/stable/
.. _MyST parser: https://myst-parser.readthedocs.io/en/latest/

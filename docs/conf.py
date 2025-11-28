# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
# import os
# import sys
# sys.path.insert(0, os.path.abspath('.'))

import subprocess
import re

# -- Project information -----------------------------------------------------

project = 'Common Fortran Template'
copyright = '2024, Met Office'
author = 'Met Office'
language = "en-GB"

# # From sphinx-sitemap
# # check if the current commit is tagged as a release (vX.Y.Z) and set the version
# GIT_TAG_OUTPUT = subprocess.check_output(["git", "tag", "--points-at", "HEAD"])
# current_tag = GIT_TAG_OUTPUT.decode().strip()
# if re.match(r"^v(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)$", current_tag):
#     version = current_tag
# else:
#     version = "latest"

# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
  "sphinx.ext.mathjax",
  "myst_parser",
]

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']

source_suffix = {
    '.rst': 'restructuredtext',
    '.txt': 'restructuredtext',
    '.md': 'markdown',
}

# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = 'pydata_sphinx_theme'

html_theme_options = {
    "content_footer_items": "last-updated",
    "icon_links": [
        {
            # Label for this link
            "name": "GitHub",
            # URL where the link will redirect
            "url": "https://github.com/MetOffice/common-fortran-template",  # required
            # Icon class (if "type": "fontawesome"), or path to local image (if "type": "local")
            "icon": "fa-brands fa-square-github",
            # The type of image to be used (see above for details)
            "type": "fontawesome",
        }
    ],
    "icon_links_label": "Quick Links",
    "navigation_with_keys": False,
    "logo": {
      "text" : project,
      "alt_text": "Met Office Logo",
      "image_light": "_static/MO_SQUARE_black_mono_for_light_backg_RBG.png",
      "image_dark": "_static/MO_SQUARE_for_dark_backg_RBG.png",
    },
    "footer_end": ["accessibility", "theme-version"],
}

html_context = {
    "accessibility": "accessibility.md",
}

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['_static']
html_css_files = ["custom.css"]

# Format for the last updated text
# html_last_updated_fmt = "%b %d %y at %H:%M"

# -- sphinx-sitemap options --------------------------------------------------

html_baseurl = 'https://metoffice.github.io/common-fortran-template/en/latest/docs/'
sitemap_url_scheme = "{version}{lang}subdir/{link}"

# -- MyST options ------------------------------------------------------------

# This allows us to use ::: to denote directives, useful for admonitions
myst_enable_extensions = ["deflist", "dollarmath", "amsmath", "smartquotes", "colon_fence", "linkify", "substitution"]
myst_heading_anchors = 2

myst_substitutions = {
  "ghrepo": "https://github.com/MetOffice/common-fortran-template/"
}

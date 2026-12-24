# Configuration of Sphinx, see https://www.sphinx-doc.org/en/master/usage/configuration.html
import logging
import os
import sys

try:
    import structcad
except ImportError:                             # not installed: the extension built in place by jobs/dev_build.sh
    sys.path.insert(0, os.path.abspath('../../python'))
    import structcad

project = 'structCAD'
author = 'Saullo G. P. Castro'
copyright = '2026, ' + author
version = release = structcad.__version__

extensions = [
    'sphinx.ext.autodoc',
    'numpydoc',
    'sphinx.ext.mathjax',
    'myst_parser',
    'nbsphinx',
    'nbsphinx_link',
]
source_suffix = {'.rst': 'restructuredtext', '.md': 'markdown'}
exclude_patterns = ['**.ipynb_checkpoints']
default_role = 'math'

autodoc_member_order = 'bysource'
# the lists of methods of the classes are not tables of contents, whose entries would need a page for each method
numpydoc_class_members_toctree = False
numpydoc_show_class_members = False

# notebooks are stored with their outputs
nbsphinx_execute = 'never'

# pages are listed by patterns, which may match nothing yet; suppress_warnings cannot name this warning, as Sphinx gives it no type
logging.getLogger('sphinx.sphinx.directives.other').addFilter(lambda r: getattr(r, 'subtype', None) != 'empty_glob')

html_theme = 'pydata_sphinx_theme'
html_title = 'structCAD'

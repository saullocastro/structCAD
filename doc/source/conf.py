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
author = 'Claude, Saullo G. P. Castro'
copyright = '2026, Saullo G. P. Castro'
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

# Every release and the branch master have their own pages, see doc/deploy.py. The workflow says which ones are built.
doc_version = os.environ.get('DOC_VERSION', 'main')
if doc_version == 'main':
    release = 'dev'                             # shows a note with a link to the latest release
    version = release
html_title = 'structCAD ' + doc_version
html_theme_options = {
    'switcher': {'json_url': 'https://saullocastro.github.io/structCAD/versions.json', 'version_match': doc_version},
    'check_switcher': False,                    # the building of pages must not depend on the site
    'navbar_end': ['version-switcher', 'theme-switcher', 'navbar-icon-links'],
    'show_version_warning_banner': True,
}

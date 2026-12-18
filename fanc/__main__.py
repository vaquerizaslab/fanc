"""
``python -m fanc`` runs the ``fanc`` command line tool.
"""
from fanc.commands.fanc_cli import main

# the guard matters: spawn-based worker processes re-import this module
if __name__ == '__main__':
    main()

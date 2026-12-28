"""Start the window (python main.py) or run a command (python main.py nodes --help)."""
import sys

from line_node_processor.cli import main

if __name__ == "__main__":
    sys.exit(main())

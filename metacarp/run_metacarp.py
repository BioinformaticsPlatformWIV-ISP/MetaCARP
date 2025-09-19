#!/usr/bin/env python
from metacarp import initialize_logging, METACARP


def main() -> None:
    """
    Runs the main workflow.
    :return: None
    """
    initialize_logging()
    main_ = METACARP()
    main_.run()


if __name__ == '__main__':
    main()

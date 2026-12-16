"""Record the launcher's and worker's peak RSS in the memory benchmark."""
import atexit
import os
import resource
import sys


def report():
    role = "worker" if "--worker" in sys.argv else "launcher"
    with open(os.environ["FDTCC_METER_FILE"], "a") as stream:
        print(role, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, file=stream)


if "FDTCC_METER_FILE" in os.environ:
    atexit.register(report)

import os
import sys

def setup_logging(run_dir, run_id):
    """
    Redirects stdout and stderr to both console and a log file.
    """
    log_path = os.path.join(run_dir, f"{run_id}_MobiCorail.log")
    log_f = open(log_path, 'w')

    class LoggerTee:
        def __init__(self, *streams):
            self.streams = streams
        def write(self, text):
            for s in self.streams:
                s.write(text)
        def flush(self):
            for s in self.streams:
                s.flush()

    sys.stdout = LoggerTee(sys.__stdout__, log_f)
    sys.stderr = LoggerTee(sys.__stderr__, log_f)
    return log_f
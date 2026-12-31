"""Resumable scoring of all completed jobs."""
from compare import *
import time
while True:
    collect()
    if len(list(root.glob('measured_*.json')))==100:
        break
    time.sleep(15)

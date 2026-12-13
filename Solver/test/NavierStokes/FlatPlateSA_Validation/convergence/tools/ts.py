# prefix every stdin line with the elapsed wall time (s) since start
import sys, time
t0 = time.monotonic()
for line in sys.stdin:
    sys.stdout.write(f'{time.monotonic()-t0:10.2f} {line}')
    sys.stdout.flush()

import sys,os;sys.argv=['x']
s=open('/tmp/ep/acq.py').read();a=s.index('K=[');b=s.index('\n',a)
s=s[:a]+"K=[f'{963-z}a' for z in list(range(-385,-600,-5))]"+s[b:s.index('print(R[0]')];exec(s)

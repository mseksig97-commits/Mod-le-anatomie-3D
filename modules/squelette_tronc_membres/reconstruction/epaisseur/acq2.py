import sys,os;sys.argv=['x']
s=open('/tmp/ep/acq.py').read();a=s.index('K=[');b=s.index('\n',a)
s=s[:a]+"K=[f'{963-z}a' for z in list(range(-380,-601,-20))+[-640,-660,-820,-850,-880,-900,-920]]"+s[b:s.index('print(R[0]')];exec(s)

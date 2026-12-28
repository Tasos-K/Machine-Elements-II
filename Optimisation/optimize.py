"""Run from this directory: python -B optimize.py [--help]"""
import argparse
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['PYTHONDONTWRITEBYTECODE']='1'
import sys
sys.dont_write_bytecode=True
from geometry import stage_one,WORKERS
from periods import stage_two,read,verify
from validate import validate
from report import publish

def main():
    parser=argparse.ArgumentParser(description='Orsted | geometry, gait periods and lift duration with peak and RMS limits')
    parser.add_argument('--stage',choices=['all','geometry','periods','check','report'],default='all')
    parser.add_argument('--lengths',choices=['equal','independent','best'],default='equal',
                        help='design carried into the period search, equal by default')
    parser.add_argument('--generations',type=int,default=38)
    parser.add_argument('--workers',type=int,default=WORKERS)
    parser.add_argument('--fresh',action='store_true',help='force new MATLAB crawling run even on a cache hit')
    parser.add_argument('--both',action='store_true',help='also enforce V10 flat peak and RMS limits for power and rpm')
    parser.add_argument('--verify',action='store_true',help='run independent V10 and lift checks in MATLAB')
    args=parser.parse_args()
    if args.workers<1 or args.generations<1:parser.error('Positive workers and generations required')
    if args.stage in ('all','geometry'):
        stage_one(args.generations,args.workers)
        if args.stage=='geometry':return
    if args.stage in ('all','periods'):
        mode=args.lengths
        if mode=='best':
            mode=min(['equal','independent'],key=lambda key:read(key+'.json')['maxTorque'])
        r=stage_two(mode,args.fresh or args.stage=='all',args.both)
    else:
        r=read('result.json')
    if args.stage!='report':
        if args.verify:verify(r)
        validate(r,matlab_check=args.verify)
    publish(r)

if __name__=='__main__':
    main()

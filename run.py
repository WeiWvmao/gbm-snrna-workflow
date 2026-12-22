import os,sys,tempfile,subprocess
def run(*args):
    subprocess.run(args,check=True)
if __name__=='__main__':
    py=sys.executable
    run(py,'preprocess/run.py','--manifest','inputs/libraries.tsv','--work','work')
    run(py,'transfer/reference.py',sys.argv[1],sys.argv[2])
    with tempfile.TemporaryDirectory(dir='work') as tmp:
        os.environ['TMPDIR']=os.path.abspath(tmp)
        run(py,'transfer/embed.py','1025329','20000','42')
        run('Rscript','--vanilla','transfer/map.R')
        run(py,'transfer/score.py','work')
        run(py,'transfer/export.py')

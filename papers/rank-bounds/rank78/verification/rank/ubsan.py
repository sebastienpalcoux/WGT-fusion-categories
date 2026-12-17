"""Re-run all C++ computations with undefined-behavior checks."""
import os
os.environ["RANK_SANITIZE"]="1"
import census
if __name__=='__main__':
    census.FLAGS=('-O2','-fsanitize=undefined','-fno-sanitize-recover=all')
    census.main()

"""Re-run both C++ computations with undefined-behavior checks."""
import census
if __name__=='__main__':
    census.FLAGS=('-O2','-fsanitize=undefined','-fno-sanitize-recover=all')
    census.main()

"""Sparse five and a packet of index one at seven."""
from runcrt74 import small

def verify():
    assert not [x for x in small(5,{7:1},[(2,0),(1,1)],9,121) if x[1]>=11]
    print("Two sparse groups at five and one seven-packet   no small exponent pairs")

if __name__=="__main__":verify()

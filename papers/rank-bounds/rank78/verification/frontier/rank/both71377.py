"""Rank at most 76, four fours, a five-packet and sparse seven and thirteen."""
from fractions import Fraction as F
from sparse76 import few

def verify():
    def c(b):
        return F(1,64)-F(1,b*b)
    top=F(1,10**8)+F(4,16)+F(1,5)+F(66,64)-1
    assert 32*c(49)>top
    assert 19*c(49)+13*c(169)>top and 7*c(49)+25*c(169)>top
    assert 14*c(49)>7*c(49)+6*c(343)
    R=top-7*c(49)-6*c(343)-13*c(169)
    assert R<F(78422,10**6)
    assert not list(few(7,2,1,13,{5:1},low=(2,2),high=(120,120)))
    h=c(10**7)
    assert 3*h+min(4*c(20),2*c(20)+2*(c(6)+c(90)))>R
    assert 5*h+min(c(6)+c(18),2*c(9))>R
    H=c(20)+c(36)+c(4*13**3)
    assert H+c(20)+2*h>R and H+2*(c(6)+c(90))+2*h>R
    E=h+c(6)
    bounds=[]
    for paired in (0,1):
        for count,missing in ((2,1),(4,0)):
            helpers=(count+2*paired+3)//4
            cost=(H+(2*(c(6)+c(90)) if paired else c(20))
                    +count*E+missing*h+helpers*c(12))
            assert cost>R
            bounds.append(cost)
    print("Seven and thirteen, allowance",R,"min paired cost",min(bounds),"CRT survivors",0)
if __name__=="__main__":
    verify()

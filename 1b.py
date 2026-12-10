import Bundnatillståndändligbrunn as BT
#import Matrisdiagonalisering
import numpy as np

kvanttal = 1
h=6.626*10**-34
c=2.998*10**8

#Bifogar mitt program för att räkna ut energinivåer då det används

#1) Räkna ut energinivåer för elektron
#2) Räkna ut enereginivåer för hål
#3) Addera på Bandgapet
#4) Plotta

#5) Repetera 1) och 3) med pålagt spänningsfält
#6) Plotta

def optolabb(brunnsdjup, brunnsbredd, me, mh, EgA, EgB):
    Eemi=np.ndarray(np.size(brunnsbredd)+2, dtype='float')
    n=0
    for a in range(np.size(brunnsbredd)):
        Eh=BT.intersections(brunnsdjup, brunnsbredd[a]/2, mh, False)
        Ee=BT.intersections(brunnsdjup, brunnsbredd[a]/2, me, False)
        Eemi[0]=EgA
        Eemi[n+1]=EgB+Eh[0]+Ee[0]+(EgA-EgB)
        Eemi[np.size(brunnsbredd)+1]=EgB
        n+=1
    return Eemi

def spänningoptolabb(brunnsdjup, brunnsbredd, me, mh, EgA, EgB):
    pass







brunnsdjup=float(input("Hur djup är elektronbrunnen, eV? "))
n=0
brunnsbredd=np.ndarray(4, dtype=float)
while n<4:
    brunnsbredd.put(n,float(input("Hur bred är brunn " + str(n+1) + ", nm? ")))
    n+=1

bandgapA = float(input("Vad är bandgapA? "))
bandgapB = float(input("Vad är bandgapB? "))
elektronmassaelektron = float(input("Hur många elektronmassor är elektronen? "))
elektronmassahål = float(input("Hur många elektronmassor är hålet? "))

print(h*c/(1.602*10**-19*optolabb(brunnsdjup,brunnsbredd, elektronmassaelektron, elektronmassahål, bandgapA, bandgapB)))
spänningoptolabb(brunnsdjup,brunnsbredd, elektronmassaelektron, elektronmassahål, bandgapA, bandgapB)
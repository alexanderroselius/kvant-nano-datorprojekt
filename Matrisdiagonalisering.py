import numpy as np
import matplotlib.pyplot as plt
e=-1
punkter=10000
def energinivå(kvanttal, a):
    return kvanttal**2*np.pi**2*197**2/(2*a**2*0.51*10**6)

def stördenergifält(brunnsbredd, fältstyrka):
    x=np.linspace(0,brunnsbredd,punkter)
    V1=e*fältstyrka*x-e*fältstyrka*brunnsbredd/2
    return V1

def egenvarden(M):
    värden = np.linalg.eigvalsh(M)
    return värden

def egenvektor(M):
    värden, vektorer = np.linalg.eigh(M)
    return vektorer

def energimatris(size, brunnsbredd, fältstyrka):
    V1=stördenergifält(brunnsbredd, fältstyrka)
    En=energinivå(size, brunnsbredd)
    M1=np.diag(En)

    M2=np.zeros((size.max(), size.max()))
    for x in size:
        for y in size:
            M2[x-1,y-1]= np.trapezoid(V1*vågfunktion(brunnsbredd, x)*vågfunktion(brunnsbredd,y), np.linspace(0,brunnsbredd,punkter))
    print(M2)
    M=M1+M2
    return M

def vågfunktion(brunnsbredd, size):
    x=np.linspace(0,brunnsbredd,punkter)
    wave=np.sqrt(2/brunnsbredd)*np.sin(size*x*np.pi/brunnsbredd)
    return wave

def waveplotting(egenvektor, brunnsbredd, fältstyrka, size, kvanttal):
    sumwave=0
    for x in size:
        sumwave+=egenvektor[x-1, kvanttal-1]*vågfunktion(brunnsbredd, x)
    x=np.linspace(0,brunnsbredd,punkter)
    plt.plot(x,sumwave**2+energinivå(kvanttal, brunnsbredd), 'red')
    plt.plot(x, np.linspace(energinivå(kvanttal, brunnsbredd), energinivå(kvanttal,brunnsbredd), punkter))
    plt.plot(x,np.linspace(0,0,punkter)+e*fältstyrka*x-e*fältstyrka*brunnsbredd/2, 'black')
    plt.plot([0,0],[-e*fältstyrka*brunnsbredd/2,2], 'black')
    plt.plot([brunnsbredd,brunnsbredd],[e*fältstyrka*brunnsbredd/2,2], 'black')
    plt.show()
    return(sumwave)

brunnsbredd=1
s=int(input("Hur stor matris? "))
fältstyrka=float(input("Hur stor är fältstyrkan? "))

size=np.linspace(1,s,s, dtype=int)


M=energimatris(size, brunnsbredd, fältstyrka)
eigenvärden=egenvarden(M)
egenvector=egenvektor(M)
print("Egenvärden är: ")
for x in eigenvärden:
    print( str(x) + ", " )
print("Egenvektorerna är: ")
for x in egenvector:
    print( str(x) + ", " )

kvanttal=1
waveplotting(egenvector, brunnsbredd, fältstyrka, size, kvanttal)
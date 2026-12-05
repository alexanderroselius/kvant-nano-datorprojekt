import numpy as np
import matplotlib.pyplot as plt

#energin förutsatt elektron
e=-1
#Antal punkter som matten sker på
punkter=10000

#Räknar ut energinivån vid ett kvanttal
def energinivå(kvanttal, a):
    return kvanttal**2*np.pi**2*197**2/(2*a**2*0.51*10**6)

#Räknar ut förskjutningen i energinivån på grund av det elektriska fältet
def stördenergifält(brunnsbredd, fältstyrka):
    x=np.linspace(0,brunnsbredd,punkter)
    V1=e*fältstyrka*x-e*fältstyrka*brunnsbredd/2
    return V1

#Räknar ut egenvärdena för en matris
def egenvarden(M):
    värden = np.linalg.eigvalsh(M)
    return värden

#Räknar ut egenvektorn av en matris
def egenvektor(M):
    värden, vektorer = np.linalg.eigh(M)
    return vektorer

#Skapar matrisen beskriven av 1a) instruktionen
def energimatris(size, brunnsbredd, fältstyrka):
    V1=stördenergifält(brunnsbredd, fältstyrka)

    En=energinivå(size, brunnsbredd)
    M1=np.diag(En) #Skapar en diagonal matris med energinivåerna

    M2=np.zeros((size.max(), size.max())) #Tom matris med storlek n x n
    for x in size:
        for y in size:
            #Fyller i en matris med integralerna för de passande vågfunktionerna
            M2[x-1,y-1]= np.trapezoid(V1*vågfunktion(brunnsbredd, x)*vågfunktion(brunnsbredd,y), np.linspace(0,brunnsbredd,punkter))
    print(M2)
    M=M1+M2 #Slår ihop matrisen
    return M

#Räknar ut hur vågfunktionen för visst kvanttal
def vågfunktion(brunnsbredd, kvanttal):
    x=np.linspace(0,brunnsbredd,punkter)
    wave=np.sqrt(2/brunnsbredd)*np.sin(kvanttal*x*np.pi/brunnsbredd)
    return wave

def waveplotting(egenvektor, brunnsbredd, fältstyrka, size, kvanttal):
    sumwave=0
    #Summerar ihop alla vågfunktioerna
    for x in size:
        sumwave+=egenvektor[x-1, kvanttal-1]*vågfunktion(brunnsbredd, x)

    x=np.linspace(0,brunnsbredd,punkter)

    #Plottar ut SANNOLIKHETEN för vågpaketet som räknades ut
    plt.plot(x,sumwave**2+energinivå(kvanttal, brunnsbredd), 'red')

    #Blandad grafik för att få det att se snyggare ut
    plt.plot(x, np.linspace(energinivå(kvanttal, brunnsbredd), energinivå(kvanttal,brunnsbredd), punkter))
    plt.plot(x,np.linspace(0,0,punkter)+e*fältstyrka*x-e*fältstyrka*brunnsbredd/2, 'black')
    plt.plot([0,0],[-e*fältstyrka*brunnsbredd/2,2], 'black')
    plt.plot([brunnsbredd,brunnsbredd],[e*fältstyrka*brunnsbredd/2,2], 'black')
    plt.show()
    return(sumwave)

brunnsbredd=int(input("Hur bred är brunnen? "))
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
import numpy as np
import matplotlib.pyplot as plt
import Bundnatillståndändligbrunn as BT

#Antal punkter som matten sker på
punkter=10000
def ändlig_korrektion(brunnsdjup, brunnsbredd, m):
    EL = BT.intersections(brunnsdjup, brunnsbredd/2, m, False)  #Ger ut energinivåerna för en ändlig brunn
    E_änd = brunnsdjup + EL                                     #Gör om så den ger energinivån från botten
    n = np.arange(1, len(EL) + 1)                               #Lista på hur många bundna tillstånd den ändliga hade
    E_oänd = energinivå(n, brunnsbredd, m)                      #Räknar ut så många tillstånd i den ändliga brunnen
    return E_änd - E_oänd                                       #Energiskillnaden mellan de bundna tillstånden

def energier_med_fält(brunnsdjup, brunnsbredd, m, F, q, N=20):
    size = np.arange(1, N + 1)                      #Skapar hur stor matrisen ska vara
    M = energimatris(size, brunnsbredd, F, m, q, False)    #Tar fram hur stor den matrisen hade varit om det varit för en oändlig brunn
    E, C = np.linalg.eigh(M)                        #Hämtar energinivåerna och egenvektorerna
    skillnad = ändlig_korrektion(brunnsdjup, brunnsbredd, m) #Energiskillnaden mellan de bundna tillstånden
    E_korr = E[0] + skillnad                        #Justerar energin i det första bundna tillståndet som fås från matrisen med ungefär hur mycket det ska sänkas för att bli ett "ändligt" tillstånd
    return E_korr, C          

#Räknar ut energinivån vid ett kvanttal
def energinivå(kvanttal, a, elektronmassa):
    return kvanttal**2*np.pi**2*197**2/(2*a**2*0.51*10**6*elektronmassa)

#Räknar ut förskjutningen i energinivån på grund av det elektriska fältet
def stördenergifält(brunnsbredd, fältstyrka, laddning):
    x=np.linspace(0,brunnsbredd,punkter)
    V1=laddning*fältstyrka*x-laddning*fältstyrka*brunnsbredd/2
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
def energimatris(size, brunnsbredd, fältstyrka, elektronmassa, laddning, brunnsdjup=1000000, oändlig=True):
    V1 = stördenergifält(brunnsbredd, fältstyrka, laddning)

    antal = len(size)

    # Diagonalmatris med energier för oändlig kvantbrunn
    if(oändlig):
        En = energinivå(size, brunnsbredd, elektronmassa)
    else:
        En = BT.intersections(brunnsdjup,brunnsbredd/2,elektronmassa,False)

        #antal = len(En)
    size = np.arange(1, antal + 1)
    M1 = np.diag(En)

    # Störningsmatris
    M2 = np.zeros((antal, antal))
    for x in size:
        for y in size:
            #Fyller i en matris med integralerna för de passande vågfunktionerna
            M2[x-1,y-1]= np.trapezoid(V1*vågfunktion(brunnsbredd, x)*vågfunktion(brunnsbredd,y), np.linspace(0,brunnsbredd,punkter))
    #print(M2)
    M=M1+M2 #Slår ihop matrisen
    return M

#Räknar ut hur vågfunktionen för visst kvanttal
def vågfunktion(brunnsbredd, kvanttal):
    x=np.linspace(0,brunnsbredd,punkter)
    wave=np.sqrt(2/brunnsbredd)*np.sin(kvanttal*x*np.pi/brunnsbredd)
    return wave

def waveplotting(egenvektor, brunnsbredd, fältstyrka, size, kvanttal, eigenvärden, laddning):
    sumwave=0
    #Summerar ihop alla vågfunktioerna
    for x in size:
        sumwave+=egenvektor[x-1, kvanttal-1]*vågfunktion(brunnsbredd, x)

    x=np.linspace(0,brunnsbredd,punkter)

    #Plottar ut SANNOLIKHETEN för vågpaketet som räknades ut
    plt.plot(x,sumwave**2+eigenvärden[kvanttal-1], 'red')
    #plt.plot(x,sumwave+eigenvärden[kvanttal-1], 'red')

    #Blandad grafik för att få det att se snyggare ut
    #plt.plot(x, np.linspace(energinivå(kvanttal, brunnsbredd), energinivå(kvanttal,brunnsbredd), punkter))
    plt.plot(x, np.linspace(eigenvärden[kvanttal-1], eigenvärden[kvanttal-1], punkter))
    plt.plot(x,np.linspace(0,0,punkter)+laddning*fältstyrka*x-laddning*fältstyrka*brunnsbredd/2, 'black')
    plt.plot([0,0],[-laddning*fältstyrka*brunnsbredd/2,eigenvärden[kvanttal-1]*2], 'black')
    plt.plot([brunnsbredd,brunnsbredd],[laddning*fältstyrka*brunnsbredd/2,eigenvärden[kvanttal-1]*2], 'black')
    plt.xlabel('nm')
    plt.ylabel('E (eV)')

    plt.show()
    return(sumwave)


if True:
    brunnsbredd=float(input("Hur bred är brunnen? "))
    s=int(input("Hur stor matris? "))
    fältstyrka=float(input("Hur stor är fältstyrkan? "))
    elektronmassa=float(input("Hur tung ? "))

    fältstyrka /= brunnsbredd

    size=np.linspace(1,s,s, dtype=int)


    M=energimatris(size, brunnsbredd, fältstyrka, elektronmassa, -1)

    eigenvärden=egenvarden(M)
    egenvector=egenvektor(M)
    print("Egenvärden är: ")
    for x in eigenvärden:
        print( str(x) + ", " )
    print("Egenvektorerna är: ")
    for x in egenvector:
        print( str(x) + ", " )

    kvanttal=1
    waveplotting(egenvector, brunnsbredd, fältstyrka, size, kvanttal, eigenvärden, -1)
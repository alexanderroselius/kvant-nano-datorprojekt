import Bundnatillståndändligbrunn as BT
import matplotlib.pyplot as plt
import Matrisdiagonalisering as MD
import numpy as np
from matplotlib.ticker import FuncFormatter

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

def waveplot(x_val, brunnsbredd, brunnsdjup, me, EgA, EL, value,n, elektron=True):
    # Halva brunnsbredden i nm
    a = brunnsbredd / 2

    x1 = np.linspace(-a, a, 1000) #X-koordinaterna för brunnen
    x2 = np.linspace(-a-0.5, -a, 500) #Svansen ut åt sidorna med +-0.5nm
    x3 = np.linspace(a, a+0.5, 500)

    k = np.sqrt(2*me*0.51*10**6*(EL+brunnsdjup)/197**2)
    k1 = np.sqrt(2*me*0.51*10**6*(-EL)/197**2)
    B = 1/np.sqrt(a + np.sin(2*k*a)/(2*k) + np.cos(k*a)**2/k1)
    D1 = B*np.cos(k*a)

    skalfaktor=0.25 #Eftersom alla x koordinater är krympta för att få plats i bild
    amplitudskala=0.1 

    if elektron:
        y1 = amplitudskala*B*np.cos(k*x1) + EL + EgA/2
        y2 = amplitudskala*D1*np.exp(k1*(x2+a)) + EL + EgA/2
        y3 = amplitudskala*D1*np.exp(-k1*(x3-a)) + EL + EgA/2
    else: #Annars är det ett hål (så uppochner)
        y1 = -amplitudskala*B*np.cos(k*x1) - (EL + EgA/2)
        y2 = -amplitudskala*D1*np.exp(k1*(x2+a)) - (EL + EgA/2)
        y3 = -amplitudskala*D1*np.exp(-k1*(x3-a)) - (EL + EgA/2)

    #Skiftar vågfunktionen till brunnen
    start = x_val[value]
    center = start + brunnsbredd*500*skalfaktor

    ax[n].plot(x1*1000*skalfaktor + center, y1, color='blue')
    ax[n].plot(x2*1000*skalfaktor + center, y2, color='blue')
    ax[n].plot(x3*1000*skalfaktor + center, y3, color='blue')

def stördwaveplot(x_val, brunnsbredd,brunnsdjup, EgA,EL,m, value, n,size, egenvektor,potential, elektron=True):
    a = brunnsbredd / 2
    x = np.linspace(-a, a, 1000) 
    xsin = x + a   

    #Något form av försök att kombinera det ändliga cosinus med skevheten som fås av en oändlig brunn med spänning
    k = np.sqrt(2*m*0.51*10**6*(EL+brunnsdjup)/197**2)
    k1 = np.sqrt(2*m*0.51*10**6*(-EL)/197**2)
    B = 1/np.sqrt(a + np.sin(2*k*a)/(2*k) + np.cos(k*a)**2/k1)
    D1 = B*np.cos(k*a)
    '''
    k  = np.sqrt(2*m*0.51e6*(EL + brunnsdjup))/197
    B  = np.cos(k*x)
    '''

    skev = np.zeros(len(x))
    for i in range(egenvektor.shape[0]):
        skev += egenvektor[i, 0] * np.sqrt(2/brunnsbredd) * np.sin((i+1)*np.pi*xsin/brunnsbredd) 
    sumwave = skev + D1#Lägger till grunden av cos()
        #Ska man addera på D1??
    sumwave /= np.sqrt(np.trapezoid(sumwave**2, x)) #Normerar funktionen

    amplitudskala = 0.05
    skalfaktor = 0.25

    start = x_val[value]
    x_plot = (x + a)*1000*skalfaktor + start #Skjuter cos() centrerad på mitten av brunnen

    if elektron:
        energi = EgA/2  + EL + potential
        y = amplitudskala*sumwave + energi
    else:
        energi = -(EgA/2  + EL + potential)
        y = -amplitudskala*sumwave + energi

    ax[n].plot(x_plot, y, color='blue')

    return sumwave
    
def optolabb(brunnsdjup, brunnsbredd, me, mh, EgA, EgB):
    Eemi=np.ndarray(np.size(brunnsbredd)+2, dtype='float') #En lista som innehåller alla utsända fotonenergier
    EeL=np.ndarray(np.size(brunnsbredd)+2, dtype='float')
    EhL=np.ndarray(np.size(brunnsbredd)+2, dtype='float')

    n=0
    for a in range(np.size(brunnsbredd)):
        Eh=BT.intersections(brunnsdjup, brunnsbredd[a]/2, mh, False)
        Ee=BT.intersections(brunnsdjup, brunnsbredd[a]/2, me, False)
        EeL[a]=Ee[0]
        EhL[a]=Eh[0]
        Eemi[n+1]=EgB+Eh[0]+Ee[0]+(EgA-EgB)
        n+=1
    Eemi[np.size(brunnsbredd)+1]=EgA
    Eemi[0]=EgB

    x_val=np.linspace(0,1000*(2*np.size(brunnsbredd)+2),1000*(2*np.size(brunnsbredd)+2))
    if True: #Ritar alla brunnar, ville bara kunna fälla bort det
        
        waveplot(x_val, brunnsbredd[0], brunnsdjup,me,EgA,EeL[0], 500,0)
        waveplot(x_val, brunnsbredd[1], brunnsdjup,me,EgA,EeL[1], 2500,0)
        waveplot(x_val, brunnsbredd[2], brunnsdjup,me,EgA,EeL[2], 4500,0)
        waveplot(x_val, brunnsbredd[3], brunnsdjup,me,EgA,EeL[3], 6500,0)

        waveplot(x_val, brunnsbredd[0], brunnsdjup,mh,EgA,EhL[0], 500,0, False)
        waveplot(x_val, brunnsbredd[1], brunnsdjup,mh,EgA,EhL[1], 2500,0, False)
        waveplot(x_val, brunnsbredd[2], brunnsdjup,mh,EgA,EhL[2], 4500,0,False)
        waveplot(x_val, brunnsbredd[3], brunnsdjup,mh,EgA,EhL[3], 6500,0,False)

        skalfaktor=0.25
        brunnsbredd=[x * skalfaktor for x in brunnsbredd]

        #Energinivåer elektron
        ax[0].set_ylabel('E (eV)')

        ax[0].plot((x_val[500],x_val[500+int(brunnsbredd[0]*1000)]),(EeL[0]+EgA/2,EeL[0]+EgA/2), color='red')
        ax[0].plot((x_val[2500],x_val[2500+int(brunnsbredd[1]*1000)]),(EeL[1]+EgA/2,EeL[1]+EgA/2), color='red')
        ax[0].plot((x_val[4500],x_val[4500+int(brunnsbredd[2]*1000)]),(EeL[2]+EgA/2,EeL[2]+EgA/2), color='red')
        ax[0].plot((x_val[6500],x_val[6500+int(brunnsbredd[3]*1000)]),(EeL[3]+EgA/2,EeL[3]+EgA/2), color='red')

        #Energinivåer hål
        ax[0].plot((x_val[500],x_val[500+int(brunnsbredd[0]*1000)]),(-EgA/2-EhL[0],-EgA/2-EhL[0]), color='red')
        ax[0].plot((x_val[2500],x_val[2500+int(brunnsbredd[1]*1000)]),(-EgA/2-EhL[1],-EgA/2-EhL[1]), color='red')
        ax[0].plot((x_val[4500],x_val[4500+int(brunnsbredd[2]*1000)]),(-EgA/2-EhL[2],-EgA/2-EhL[2]), color='red')
        ax[0].plot((x_val[6500],x_val[6500+int(brunnsbredd[3]*1000)]),(-EgA/2-EhL[3],-EgA/2-EhL[3]), color='red')

        #Övre kanten övre brunnar
        ax[0].plot(x_val[0:500],np.linspace(0,0,500)+EgA/2, color='black')
        ax[0].plot(x_val[500+int(brunnsbredd[0]*1000):2500],np.zeros(len(x_val[500+int(brunnsbredd[0]*1000):2500]))+EgA/2, color='black')
        ax[0].plot(x_val[2500+int(brunnsbredd[1]*1000):4500],np.zeros(len(x_val[2500+int(brunnsbredd[1]*1000):4500]))+EgA/2, color='black')
        ax[0].plot(x_val[4500+int(brunnsbredd[2]*1000):6500],np.zeros(len(x_val[4500+int(brunnsbredd[2]*1000):6500]))+EgA/2, color='black')
        ax[0].plot(x_val[6500+int(brunnsbredd[3]*1000):8500],np.zeros(len(x_val[6500+int(brunnsbredd[3]*1000):8500]))+EgA/2, color='black')

        #Vertikala linjer övre brunnar
        ax[0].plot((x_val[500], x_val[500]), (EgA/2, EgA/2-brunnsdjup), color='black')
        ax[0].plot((x_val[500+int(brunnsbredd[0]*1000)], x_val[500+int(brunnsbredd[0]*1000)]), (EgA/2, EgA/2-brunnsdjup), color='black')
        ax[0].plot((x_val[2500], x_val[2500]), (EgA/2, EgA/2-brunnsdjup), color='black')
        ax[0].plot((x_val[2500+int(brunnsbredd[1]*1000)], x_val[2500+int(brunnsbredd[1]*1000)]), (EgA/2, EgA/2-brunnsdjup), color='black')
        ax[0].plot((x_val[4500], x_val[4500]), (EgA/2, EgA/2-brunnsdjup), color='black')
        ax[0].plot((x_val[4500+int(brunnsbredd[2]*1000)], x_val[4500+int(brunnsbredd[2]*1000)]), (EgA/2, EgA/2-brunnsdjup), color='black')
        ax[0].plot((x_val[6500], x_val[6500]), (EgA/2, EgA/2-brunnsdjup), color='black')
        ax[0].plot((x_val[6500+int(brunnsbredd[3]*1000)], x_val[6500+int(brunnsbredd[3]*1000)]), (EgA/2, EgA/2-brunnsdjup), color='black')

        #Toppen av nedre brunnar
        ax[0].plot(x_val[0:500],np.linspace(0,0,500)-EgA/2, color='black')
        ax[0].plot(x_val[500+int(brunnsbredd[0]*1000):2500],np.zeros(len(x_val[500+int(brunnsbredd[0]*1000):2500]))-EgA/2, color='black')
        ax[0].plot(x_val[2500+int(brunnsbredd[1]*1000):4500],np.zeros(len(x_val[2500+int(brunnsbredd[1]*1000):4500]))-EgA/2, color='black')
        ax[0].plot(x_val[4500+int(brunnsbredd[2]*1000):6500],np.zeros(len(x_val[4500+int(brunnsbredd[2]*1000):6500]))-EgA/2, color='black')
        ax[0].plot(x_val[6500+int(brunnsbredd[3]*1000):8500],np.zeros(len(x_val[6500+int(brunnsbredd[3]*1000):8500]))-EgA/2, color='black')

        #Botten i övre brunnar
        ax[0].plot(x_val[500:500+int(brunnsbredd[0]*1000)],np.linspace(0,0,int(brunnsbredd[0]*1000))+EgA/2-brunnsdjup, color='black')
        ax[0].plot(x_val[2500:2500+int(brunnsbredd[1]*1000)],np.linspace(0,0,int(brunnsbredd[1]*1000))+EgA/2-brunnsdjup, color='black')
        ax[0].plot(x_val[4500:4500+int(brunnsbredd[2]*1000)],np.linspace(0,0,int(brunnsbredd[2]*1000))+EgA/2-brunnsdjup, color='black')
        ax[0].plot(x_val[6500:6500+int(brunnsbredd[3]*1000)],np.linspace(0,0,int(brunnsbredd[3]*1000))+EgA/2-brunnsdjup, color='black')

        #Botten i nedre brunnar
        ax[0].plot(x_val[500:500+int(brunnsbredd[0]*1000)],np.linspace(0,0,int(brunnsbredd[0]*1000))-EgA/2+brunnsdjup, color='black')
        ax[0].plot(x_val[2500:2500+int(brunnsbredd[1]*1000)],np.linspace(0,0,int(brunnsbredd[1]*1000))-EgA/2+brunnsdjup, color='black')
        ax[0].plot(x_val[4500:4500+int(brunnsbredd[2]*1000)],np.linspace(0,0,int(brunnsbredd[2]*1000))-EgA/2+brunnsdjup, color='black')
        ax[0].plot(x_val[6500:6500+int(brunnsbredd[3]*1000)],np.linspace(0,0,int(brunnsbredd[3]*1000))-EgA/2+brunnsdjup, color='black')

        #Vertikala linjer nedre brunnar
        ax[0].plot((x_val[500], x_val[500]), (-EgA/2, -EgA/2+brunnsdjup), color='black')
        ax[0].plot((x_val[500+int(brunnsbredd[0]*1000)], x_val[500+int(brunnsbredd[0]*1000)]), (-EgA/2, -EgA/2+brunnsdjup), color='black')
        ax[0].plot((x_val[2500], x_val[2500]), (-EgA/2, -EgA/2+brunnsdjup), color='black')
        ax[0].plot((x_val[2500+int(brunnsbredd[1]*1000)], x_val[2500+int(brunnsbredd[1]*1000)]), (-EgA/2, -EgA/2+brunnsdjup), color='black')
        ax[0].plot((x_val[4500], x_val[4500]), (-EgA/2, -EgA/2+brunnsdjup), color='black')
        ax[0].plot((x_val[4500+int(brunnsbredd[2]*1000)], x_val[4500+int(brunnsbredd[2]*1000)]), (-EgA/2, -EgA/2+brunnsdjup), color='black')
        ax[0].plot((x_val[6500], x_val[6500]), (-EgA/2, -EgA/2+brunnsdjup), color='black')
        ax[0].plot((x_val[6500+int(brunnsbredd[3]*1000)], x_val[6500+int(brunnsbredd[3]*1000)]), (-EgA/2, -EgA/2+brunnsdjup), color='black')
    
        ax[0].xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x / 250:g}"))
        ax[0].set_xlabel("nm")
    
    return Eemi

def spänningoptolabb(brunnsdjup, brunnsbredd, me, mh, EgA, EgB, spänningsfall):
    Eemi=np.ndarray(np.size(brunnsbredd)+2, dtype='float')
    EeL=np.ndarray(np.size(brunnsbredd)+2, dtype='float')
    EhL=np.ndarray(np.size(brunnsbredd)+2, dtype='float')

    elektronvektorer = []
    hålvektorer = []
    size = 20 #Hur stor matris, större-> bättre men längre tid


    F = spänningsfall / sum(brunnsbredd) #Förutsätter att spänningen bara faller över brunnarna

    #Räknar ut hur mycket potentialen har påverkat vid en viss punkt, utgår från de fyra mittpunkterna på brunnarna
    potential_e = []
    potential_h = []
    position = 0
    for i in range(len(brunnsbredd)):
        center = position + brunnsbredd[i]/2
        potential_e.append(-F*center)
        potential_h.append(F*center)
        position += brunnsbredd[i]

    for a in range(np.size(brunnsbredd)):
        #Utkommenterat ger skevhet om det hade varit oändlig brunn
        '''
        # Skapar matriser för varje enskild brunn
        Me = MD.energimatris(size, brunnsbredd[a],F, me, -1, brunnsdjup)
        Mh = MD.energimatris(size, brunnsbredd[a],F, mh, 1, brunnsdjup)

        # Beräknar egenvärden och egenvektorer
        Ee, Ce = np.linalg.eigh(Me)
        Eh, Ch = np.linalg.eigh(Mh)
        '''
        #Räknar ut ish hur den oändliga metoden ser ut i en ändlig brunn
        #Räknar ut hur mycket oändliga tillstånd ska sänkas för att matcha ändliga tillstånd, och applicerar det sedan på värdet från matrisen.
        Ee, Ce = MD.energier_med_fält(brunnsdjup, brunnsbredd[a], me, F, -1, size)
        Eh, Ch = MD.energier_med_fält(brunnsdjup, brunnsbredd[a], mh, F,  1, size)

        EeL[a] = Ee[0] - brunnsdjup
        EhL[a] = Eh[0] - brunnsdjup

        Eemi[np.size(brunnsbredd)+1]=EgA
        Eemi[0]=EgB
        Eemi[a+1] = EgA + EeL[a] + EhL[a] #Energin på fotonerna som skickas ut
        #Eemi[a+1]=EgB+Eh[0]+Ee[0]+(EgA-EgB)
        #EeL[a] = Ee[0]
        #EhL[a] = Eh[0]

        elektronvektorer.append(Ce) #Lista av egenvektorerna för elektroner
        hålvektorer.append(Ch)      #Lista av egenvektorer för hål

    x_val=np.linspace(0,1000*(2*np.size(brunnsbredd)+2),1000*(2*np.size(brunnsbredd)+2))
    if True: #Ritar alla brunnar, ville bara kunna fälla bort det

        stördwaveplot(x_val, brunnsbredd[0], brunnsdjup,EgA,EeL[0],me, 500,1, size, elektronvektorer[0], potential_e[0])
        stördwaveplot(x_val, brunnsbredd[1], brunnsdjup,EgA,EeL[1],me, 2500,1, size, elektronvektorer[1], potential_e[1])
        stördwaveplot(x_val, brunnsbredd[2], brunnsdjup,EgA,EeL[2],me, 4500,1, size, elektronvektorer[2], potential_e[2])
        stördwaveplot(x_val, brunnsbredd[3], brunnsdjup,EgA,EeL[3],me, 6500,1, size, elektronvektorer[3], potential_e[3])

        stördwaveplot(x_val, brunnsbredd[0], brunnsdjup,EgA,EhL[0],mh, 500,1, size, hålvektorer[0], potential_h[0], False)
        stördwaveplot(x_val, brunnsbredd[1], brunnsdjup,EgA,EhL[1],mh, 2500,1, size, hålvektorer[1], potential_h[1], False)
        stördwaveplot(x_val, brunnsbredd[2], brunnsdjup,EgA,EhL[2],mh, 4500,1, size, hålvektorer[2], potential_h[2], False)
        stördwaveplot(x_val, brunnsbredd[3], brunnsdjup,EgA,EhL[3],mh, 6500,1, size, hålvektorer[3], potential_h[3], False)

        skalfaktor=0.25

        brunnsbredd_plot=[x * skalfaktor for x in brunnsbredd]

        #Energinivåer elektron
        ax[1].plot((x_val[500],x_val[500+int(brunnsbredd_plot[0]*1000)]),(EeL[0]+EgA/2+potential_e[0],)*2, color='red')
        ax[1].plot((x_val[2500],x_val[2500+int(brunnsbredd_plot[1]*1000)]),(EeL[1]+EgA/2+potential_e[1],)*2, color='red')
        ax[1].plot((x_val[4500],x_val[4500+int(brunnsbredd_plot[2]*1000)]),(EeL[2]+EgA/2+potential_e[2],)*2, color='red')
        ax[1].plot((x_val[6500],x_val[6500+int(brunnsbredd_plot[3]*1000)]),(EeL[3]+EgA/2+potential_e[3],)*2, color='red')

        #Energinivåer hål
        ax[1].plot((x_val[500],x_val[500+int(brunnsbredd_plot[0]*1000)]),(-EhL[0]-EgA/2-potential_h[0],)*2, color='red')
        ax[1].plot((x_val[2500],x_val[2500+int(brunnsbredd_plot[1]*1000)]),(-EhL[1]-EgA/2-potential_h[1],)*2, color='red')
        ax[1].plot((x_val[4500],x_val[4500+int(brunnsbredd_plot[2]*1000)]),(-EhL[2]-EgA/2-potential_h[2],)*2, color='red')
        ax[1].plot((x_val[6500],x_val[6500+int(brunnsbredd_plot[3]*1000)]),(-EhL[3]-EgA/2-potential_h[3],)*2, color='red')

        #Övre kanten övre brunnar
        ax[1].plot(x_val[0:500],np.linspace(0,0,500)+EgA/2, color='black')
        ax[1].plot(x_val[500+int(brunnsbredd_plot[0]*1000):2500],np.linspace(0,0,len(x_val[500+int(brunnsbredd_plot[0]*1000):2500]))+EgA/2-F*brunnsbredd[0], color='black')
        ax[1].plot(x_val[2500+int(brunnsbredd_plot[1]*1000):4500],np.zeros(len(x_val[2500+int(brunnsbredd_plot[1]*1000):4500]))+EgA/2-(F * sum(brunnsbredd[:2])), color='black')
        ax[1].plot(x_val[4500+int(brunnsbredd_plot[2]*1000):6500],np.zeros(len(x_val[4500+int(brunnsbredd_plot[2]*1000):6500]))+EgA/2-(F * sum(brunnsbredd[:3])), color='black')
        ax[1].plot(x_val[6500+int(brunnsbredd_plot[3]*1000):8500],np.zeros(len(x_val[6500+int(brunnsbredd_plot[3]*1000):8500]))+EgA/2-(F * sum(brunnsbredd[:4])), color='black')

        #Vertikala linjer övre brunnar
        ax[1].plot((x_val[500], x_val[500]), (EgA/2, EgA/2-brunnsdjup), color='black')
        ax[1].plot((x_val[500+int(brunnsbredd_plot[0]*1000)], x_val[500+int(brunnsbredd_plot[0]*1000)]), (EgA/2-F*brunnsbredd[0], EgA/2-brunnsdjup-F*brunnsbredd[0]), color='black')
        ax[1].plot((x_val[2500], x_val[2500]), (EgA/2-F*brunnsbredd[0], EgA/2-brunnsdjup-F*brunnsbredd[0]), color='black')
        ax[1].plot((x_val[2500+int(brunnsbredd_plot[1]*1000)], x_val[2500+int(brunnsbredd_plot[1]*1000)]), (EgA/2-(F * sum(brunnsbredd[:2])), EgA/2-brunnsdjup-(F * sum(brunnsbredd[:2]))), color='black')
        ax[1].plot((x_val[4500], x_val[4500]), (EgA/2-(F * sum(brunnsbredd[:2])), EgA/2-brunnsdjup-(F * sum(brunnsbredd[:2]))), color='black')
        ax[1].plot((x_val[4500+int(brunnsbredd_plot[2]*1000)], x_val[4500+int(brunnsbredd_plot[2]*1000)]), (EgA/2-(F * sum(brunnsbredd[:3])), EgA/2-brunnsdjup-(F * sum(brunnsbredd[:3]))), color='black')
        ax[1].plot((x_val[6500], x_val[6500]), (EgA/2-(F * sum(brunnsbredd[:3])), EgA/2-brunnsdjup-(F * sum(brunnsbredd[:3]))), color='black')
        ax[1].plot((x_val[6500+int(brunnsbredd_plot[3]*1000)], x_val[6500+int(brunnsbredd_plot[3]*1000)]), (EgA/2-(F * sum(brunnsbredd[:4])), EgA/2-brunnsdjup-(F * sum(brunnsbredd[:4]))), color='black')

        #Toppen av nedre brunnar
        ax[1].plot(x_val[0:500],np.linspace(0,0,500)-EgA/2, color='black')
        ax[1].plot(x_val[500+int(brunnsbredd_plot[0]*1000):2500],np.zeros(len(x_val[500+int(brunnsbredd_plot[0]*1000):2500]))-EgA/2-F*brunnsbredd[0], color='black')
        ax[1].plot(x_val[2500+int(brunnsbredd_plot[1]*1000):4500],np.zeros(len(x_val[2500+int(brunnsbredd_plot[1]*1000):4500]))-EgA/2-(F * sum(brunnsbredd[:2])), color='black')
        ax[1].plot(x_val[4500+int(brunnsbredd_plot[2]*1000):6500],np.zeros(len(x_val[4500+int(brunnsbredd_plot[2]*1000):6500]))-EgA/2-(F * sum(brunnsbredd[:3])), color='black')
        ax[1].plot(x_val[6500+int(brunnsbredd_plot[3]*1000):8500],np.zeros(len(x_val[6500+int(brunnsbredd_plot[3]*1000):8500]))-EgA/2-(F * sum(brunnsbredd[:4])), color='black')
        
        #Botten i övre brunnar
        ax[1].plot(x_val[500:500+int(brunnsbredd_plot[0]*1000)],np.linspace(0,-F*brunnsbredd[0],int(brunnsbredd_plot[0]*1000))+EgA/2-brunnsdjup, color='black')
        ax[1].plot(x_val[2500:2500+int(brunnsbredd_plot[1]*1000)],np.linspace(-F*brunnsbredd[0],-(F * sum(brunnsbredd[:2])),int(brunnsbredd_plot[1]*1000))+EgA/2-brunnsdjup, color='black')
        ax[1].plot(x_val[4500:4500+int(brunnsbredd_plot[2]*1000)],np.linspace(-(F * sum(brunnsbredd[:2])),-(F * sum(brunnsbredd[:3])),int(brunnsbredd_plot[2]*1000))+EgA/2-brunnsdjup, color='black')
        ax[1].plot(x_val[6500:6500+int(brunnsbredd_plot[3]*1000)],np.linspace(-(F * sum(brunnsbredd[:3])),-(F * sum(brunnsbredd[:4])),int(brunnsbredd_plot[3]*1000))+EgA/2-brunnsdjup, color='black')

        #Botten i nedre brunnar
        ax[1].plot(x_val[500:500+int(brunnsbredd_plot[0]*1000)],np.linspace(0,-F*brunnsbredd[0],int(brunnsbredd_plot[0]*1000))-EgA/2+brunnsdjup, color='black')
        ax[1].plot(x_val[2500:2500+int(brunnsbredd_plot[1]*1000)],np.linspace(-F*brunnsbredd[0],-(F * sum(brunnsbredd[:2])),int(brunnsbredd_plot[1]*1000))-EgA/2+brunnsdjup, color='black')
        ax[1].plot(x_val[4500:4500+int(brunnsbredd_plot[2]*1000)],np.linspace(-(F * sum(brunnsbredd[:2])),-(F * sum(brunnsbredd[:3])),int(brunnsbredd_plot[2]*1000))-EgA/2+brunnsdjup, color='black')
        ax[1].plot(x_val[6500:6500+int(brunnsbredd_plot[3]*1000)],np.linspace(-(F * sum(brunnsbredd[:3])),-(F * sum(brunnsbredd[:4])),int(brunnsbredd_plot[3]*1000))-EgA/2+brunnsdjup, color='black')

        #Vertikala linjer nedre brunnar
        ax[1].plot((x_val[500], x_val[500]), (-EgA/2, -EgA/2+brunnsdjup), color='black')
        ax[1].plot((x_val[500+int(brunnsbredd_plot[0]*1000)], x_val[500+int(brunnsbredd_plot[0]*1000)]), (-EgA/2-F*brunnsbredd[0], -EgA/2+brunnsdjup-F*brunnsbredd[0]), color='black')
        ax[1].plot((x_val[2500], x_val[2500]), (-EgA/2-F*brunnsbredd[0], -EgA/2+brunnsdjup-F*brunnsbredd[0]), color='black')
        ax[1].plot((x_val[2500+int(brunnsbredd_plot[1]*1000)], x_val[2500+int(brunnsbredd_plot[1]*1000)]), (-EgA/2-(F * sum(brunnsbredd[:2])), -EgA/2+brunnsdjup-(F * sum(brunnsbredd[:2]))), color='black')
        ax[1].plot((x_val[4500], x_val[4500]), (-EgA/2-(F * sum(brunnsbredd[:2])), -EgA/2+brunnsdjup-(F * sum(brunnsbredd[:2]))), color='black')
        ax[1].plot((x_val[4500+int(brunnsbredd_plot[2]*1000)], x_val[4500+int(brunnsbredd_plot[2]*1000)]), (-EgA/2-(F * sum(brunnsbredd[:3])), -EgA/2+brunnsdjup-(F * sum(brunnsbredd[:3]))), color='black')
        ax[1].plot((x_val[6500], x_val[6500]), (-EgA/2-(F * sum(brunnsbredd[:3])), -EgA/2+brunnsdjup-(F * sum(brunnsbredd[:3]))), color='black')
        ax[1].plot((x_val[6500+int(brunnsbredd_plot[3]*1000)], x_val[6500+int(brunnsbredd_plot[3]*1000)]), (-EgA/2-(F * sum(brunnsbredd[:4])), -EgA/2+brunnsdjup-(F * sum(brunnsbredd[:4]))), color='black')

        ax[1].xaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x / 250:g}"))
        ax[1].set_xlabel("nm")

    return Eemi

fig, ax = plt.subplots(1, 2,figsize=(12, 6))

asking=False
brunnsbredd=np.array(4, dtype=float)

brunnsbredd= [3.6, 2.8, 1.8, 1.4]
spänningsfall=0.5

if asking:
    brunnsdjup=float(input("Hur djup är elektronbrunnen, eV? "))
    n=0
    while n<4:
        brunnsbredd.put(n,float(input("Hur bred är brunn " + str(n+1) + ", nm? ")))
        n+=1
    spänningsfall = float(input("Vad är spänningsfallet? "))
    bandgapA = float(input("Vad är bandgapA? "))
    bandgapB = float(input("Vad är bandgapB? "))
    elektronmassaelektron = float(input("Hur många elektronmassor är elektronen? "))
    elektronmassahål = float(input("Hur många elektronmassor är hålet? "))
    print(h*c/(1.602*10**-19*optolabb(brunnsdjup,brunnsbredd, elektronmassaelektron, elektronmassahål, bandgapA, bandgapB)))
    spänningoptolabb(brunnsdjup,brunnsbredd, elektronmassaelektron, elektronmassahål, bandgapA, bandgapB)


brunnsbredd= [3.6725, 2.825, 1.9775, 1.4125]

print(optolabb(0.22,brunnsbredd, 0.067, 0.48, 1.96, 1.52))
energi=optolabb(0.22,brunnsbredd, 0.067, 0.48, 1.96, 1.52)

for x in energi:
    print(str(round(10**9*h*c/(1.602*10**-19*x), 2)) + " nm", end=' ') #Printar våglängden för brunnarna utan extra spänning

energispänning=spänningoptolabb(0.22,brunnsbredd,0.067, 0.48, 1.96, 1.52, spänningsfall)
print()
for x in energispänning:
    print(str(round(10**9*h*c/(1.602*10**-19*x),2)) + "nm", end=' ') #Printar våglängden för brunnarna med spänning
print()
for x in range(1,5):
    print(str(round(-10**9*h*c/(1.602*10**-19*energi[x])+10**9*h*c/(1.602*10**-19*energispänning[x]),2)) + " nm skillnad")

plt.show()
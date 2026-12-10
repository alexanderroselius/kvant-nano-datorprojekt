import numpy as np
import matplotlib.pyplot as plt



def intersections(brunnsdjup, brunnsbredd, elektronmassa, show=True):
    fig, ax = plt.subplots(1, 3)
    points=5000000
    x=np.linspace(-brunnsdjup+0.0000001,-0.0000001,points)
    #y1j=np.sin(np.sqrt(2*brunnsbredd**2*elektronmassa*0.51*(10**6)*(x+brunnsdjup)/197**2))
    y1=np.sin(np.sqrt(2*brunnsbredd**2*elektronmassa*0.51*(10**6)*(x+brunnsdjup)/197**2))
    y2j=np.sqrt(-x/(brunnsdjup+x))*np.cos(np.sqrt(2*brunnsbredd**2*0.51*10**6*elektronmassa*(x+brunnsdjup)/197**2))
    y2u=-np.sqrt((x+brunnsdjup)/-x)*np.cos(np.sqrt(2*brunnsbredd**2*0.51*10**6*elektronmassa*(x+brunnsdjup)/197**2))
    ax[0].plot(x, y1, color='red')
    ax[0].plot(x, y2j, color='blue')

    ax[1].plot(x, y1, color='red')
    ax[1].plot(x, y2u, color='blue')

    ax[2].plot(x, y1, color='red')
    #ax[2].plot(x, y1, color='red')
    ax[2].plot(x, y2j, color='blue')
    ax[2].plot(x, y2u, color='blue')

    interj = np.argwhere(np.diff(np.sign(y1 - y2j)))
    ax[2].plot(x[interj], y2j[interj], 'go')
    interu = np.argwhere(np.diff(np.sign(y1 - y2u)))
    ax[2].plot(x[interu], y2u[interu], 'go')
    intersections = np.concatenate((interj.flatten(), interu.flatten()))
    intersections = np.sort(intersections)
    if(show):
        print("De olika engerinivåerna finns vid: ", end=' ')
        print(x[intersections], end= '')
        #print("Jämna energier:", x[interj])
        #print("Udda energier:", x[interu])
        print("eV")

    ax[0].set_xlim(-brunnsdjup,0)
    ax[1].set_xlim(-brunnsdjup,0)
    ax[2].set_xlim(-brunnsdjup,0)
    ax[0].set_ylim(-10,10)
    ax[1].set_ylim(-10,10)
    ax[2].set_ylim(-10,10)
    if(show):
        plt.show()
    plt.close(fig)
    return x[intersections]

def infbrunn(brunnsbredd, kvanttal, partikelmassa, show=True):
    E=(197**2*np.pi**2*kvanttal**2)/(2*0.51*partikelmassa*10**6*brunnsbredd**2)
    if(show):
        kx=np.linspace(0,kvanttal+4, kvanttal+5)
        Ex=(197**2*np.pi**2*kx**2)/(2*0.51*partikelmassa*10**6*brunnsbredd**2)
        x=np.linspace(0,brunnsbredd,1000)
        y=np.sqrt(2/brunnsbredd)*np.sin(kvanttal*x*np.pi/brunnsbredd)+E
        ax[0].plot([-brunnsbredd/2,brunnsbredd/2],[Ex,Ex])
        ax[0].plot([-brunnsbredd/2,brunnsbredd/2],[0,0], color='black')
        ax[0].plot([-brunnsbredd/2,-brunnsbredd/2],[0,Ex[-1]],color='black')
        ax[0].plot([brunnsbredd/2,brunnsbredd/2],[0,Ex[-1]],color='black')
        ax[0].set_xlabel('nm')
        ax[0].set_ylabel('eV')
        ax[0].plot(x-brunnsbredd/2,y)
        ax[0].set_title("Oändlig kvantbrunn")
    return E

def uninfbrunn(brunnsbredd, brunnsdjup, elektronenergi, partikelmassa, kvanttal):    
    x_val=np.linspace(-brunnsbredd,brunnsbredd,1000)
    k=np.sqrt(2*partikelmassa*0.51*10**6*(elektronenergi[kvanttal-1]+brunnsdjup)/197**2)
    k1=np.sqrt(2*partikelmassa*0.51*10**6*(-elektronenergi[kvanttal-1])/197**2)
    B=1/(np.sqrt(brunnsbredd+np.sin(2*k*brunnsbredd)/(2*k) + np.cos(brunnsbredd*k)**2/k1))
    D1=B*np.cos(k*brunnsbredd)*np.exp(brunnsbredd*k1)
    A=1/(np.sqrt(brunnsbredd-np.sin(2*k*brunnsbredd)/(2*k) + np.sin(brunnsbredd*k)**2/k1))
    D2=A*np.sin(k*brunnsbredd)*np.exp(brunnsbredd*k1)

    if((kvanttal)%2==0):
        x1=np.linspace(-2*brunnsbredd,-brunnsbredd,1000)
        y1=-D2*np.exp(k1*x1)+elektronenergi[kvanttal-1]+brunnsdjup
        x2=np.linspace(brunnsbredd,2*brunnsbredd,1000)
        y2=D2*np.exp(-k1*x2)+elektronenergi[kvanttal-1]+brunnsdjup
        y=A*np.sin(k*x_val)+elektronenergi[kvanttal-1]+brunnsdjup
    else:
        x1=np.linspace(-2*brunnsbredd,-brunnsbredd,1000)
        y1=D1*np.exp(k1*x1)+elektronenergi[kvanttal-1]+brunnsdjup
        x2=np.linspace(brunnsbredd,2*brunnsbredd,1000)
        y2=D1*np.exp(-k1*x2)+elektronenergi[kvanttal-1]+brunnsdjup
        y=B*np.cos(k*x_val)+elektronenergi[kvanttal-1]+brunnsdjup
    
    ax[1].plot(x1,np.linspace(0,0,1000)+brunnsdjup, color='black')
    ax[1].plot(x2,np.linspace(0,0,1000)+brunnsdjup, color='black')
    ax[1].plot([-brunnsbredd,brunnsbredd],[elektronenergi+brunnsdjup,elektronenergi+brunnsdjup])
    ax[1].plot([-brunnsbredd,brunnsbredd],[-brunnsdjup+brunnsdjup,-brunnsdjup+brunnsdjup], color='black')
    ax[1].plot([-brunnsbredd,-brunnsbredd],[0+brunnsdjup,-brunnsdjup+brunnsdjup],color='black')
    ax[1].plot([brunnsbredd,brunnsbredd],[0+brunnsdjup,-brunnsdjup+brunnsdjup],color='black')

    ax[1].set_xlabel('nm')
    ax[1].set_ylabel('eV')
    ax[1].plot(x_val,y, color='red')
    ax[1].plot(x1,y1, color='red')
    ax[1].plot(x2,y2, color='red')
    ax[1].set_title("Ändlig kvantbrunn")


if "__name__"=="__main__":
    brunnsdjup=input("Hur djup är elektronbrunnen, eV? ")
    brunnsbredd=input("Hur bred är brunnen, nm? ")
    elektronmassa = input("Hur många elektronmassor är det? ")
    kvanttal = input("Vilket kvanttal? ")

    try:
        brunnsdjup=float(brunnsdjup)
        brunnsbredd=float(brunnsbredd)
        elektronmassa=float(elektronmassa)
        kvanttal=int(kvanttal)

    except:
        raise("Ej tal")
    fig, ax = plt.subplots(1, 2,figsize=(12, 6))
    ax[0].set_xlim(-brunnsbredd-1, brunnsbredd+1)
    ax[1].set_xlim(-brunnsbredd-1, brunnsbredd+1)
    ax[0].set_ylim(-1, brunnsdjup+1)
    ax[1].set_ylim(-1, brunnsdjup+1)

    energivärden = intersections(brunnsdjup,brunnsbredd/2,elektronmassa,True)
    print(energivärden)
    print(infbrunn(brunnsbredd,kvanttal,elektronmassa))
    uninfbrunn(brunnsbredd/2,brunnsdjup, energivärden, elektronmassa, kvanttal)
    plt.show()

    #V0=4 nm : 0.1-10
    '''
    n=np.linspace(1,5,6)
    for x in np.linspace(0.4,10,100):
        energier = intersections(4, x/2, 1, False)
        plt.scatter(np.full(len(energier), x),energier,color='blue', s=2)
        energi = infbrunn(x, n, 1, False)
        plt.scatter(np.full(len(n), x), energi-4, color='red', s=2)
        plt.xlabel('nm')
        plt.ylabel('eV')
    plt.show()
    '''
    '''
    #nm=4 V0 : 1-100
    for x in np.linspace(0.1,75,100):
        energier = intersections(x, 2, 1, False)
        plt.scatter(x,energier[0]+x,color='blue', s=2)
        energi = infbrunn(4, 1, 1, False)
        plt.scatter(x, energi, color='red', s=2)
        plt.xlabel('V0')
        plt.ylabel('Energi i första tillståndet')
    plt.show()

    '''
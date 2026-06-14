import numpy as np


def viridis():
    viridis5 = (253/255, 231/255, 37/255)
    viridis4 = (94/255, 201/255, 98/255)
    viridis3 = (33/255, 145/255, 140/255)
    viridis2 = (59/255, 82/255, 139/255)
    viridis1 = (68/255, 1/255, 84/255)

    R1=np.linspace(viridis1[0],viridis2[0],26)
    G1=np.linspace(viridis1[1],viridis2[1],26)
    B1=np.linspace(viridis1[2],viridis2[2],26)

    R2=np.linspace(viridis2[0],viridis3[0],26)
    G2=np.linspace(viridis2[1],viridis3[1],26)
    B2=np.linspace(viridis2[2],viridis3[2],26)

    R3=np.linspace(viridis3[0],viridis4[0],26)
    G3=np.linspace(viridis3[1],viridis4[1],26)
    B3=np.linspace(viridis3[2],viridis4[2],26)

    R4=np.linspace(viridis4[0],viridis5[0],26)
    G4=np.linspace(viridis4[1],viridis5[1],26)
    B4=np.linspace(viridis4[2],viridis5[2],26)

    R=np.concatenate((R1[:-1],R2[:-1],R3[:-1],R4),axis=None)
    G=np.concatenate((G1[:-1],G2[:-1],G3[:-1],G4),axis=None)
    B=np.concatenate((B1[:-1],B2[:-1],B3[:-1],B4),axis=None)

    viridis=[]
    for index in range(0,101,1):
        viridis.append((R[index],G[index],B[index]))
    return viridis

def plasma():
    plasma5 = (237/255, 252/255, 27/255)
    plasma4 = (245/255, 135/255, 48/255)
    plasma3 = (190/255, 48/255, 101/255)
    plasma2 = (87/255, 0/255, 151/255)
    plasma1 = (15/255, 0/255, 118/255)

    R1=np.linspace(plasma1[0],plasma2[0],26)
    G1=np.linspace(plasma1[1],plasma2[1],26)
    B1=np.linspace(plasma1[2],plasma2[2],26)

    R2=np.linspace(plasma2[0],plasma3[0],26)
    G2=np.linspace(plasma2[1],plasma3[1],26)
    B2=np.linspace(plasma2[2],plasma3[2],26)

    R3=np.linspace(plasma3[0],plasma4[0],26)
    G3=np.linspace(plasma3[1],plasma4[1],26)
    B3=np.linspace(plasma3[2],plasma4[2],26)

    R4=np.linspace(plasma4[0],plasma5[0],26)
    G4=np.linspace(plasma4[1],plasma5[1],26)
    B4=np.linspace(plasma4[2],plasma5[2],26)

    R2=np.concatenate((R1[:-1],R2[:-1],R3[:-1],R4),axis=None)
    G2=np.concatenate((G1[:-1],G2[:-1],G3[:-1],G4),axis=None)
    B2=np.concatenate((B1[:-1],B2[:-1],B3[:-1],B4),axis=None)


    plasma=[]
    for index in range(0,101,1):

        plasma.append((R2[index],G2[index],B2[index]))
    return plasma

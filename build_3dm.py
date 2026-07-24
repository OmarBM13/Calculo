# -*- coding: utf-8 -*-
"""Genera un archivo Rhino 3DM auténtico de la hélice D80/P112 del catamarán.
Geometría de malla editable: núcleo y tres palas como objetos separados.
"""
import math, os, hashlib
import numpy as np
import rhino3dm

OUT = "helice_catamaran_80mm_RH.3dm"
VERIFY = "verificacion_3dm.txt"
D, R, PITCH = 80.0, 40.0, 112.0
HUB_D, HUB_LEN, BORE_D = 16.0, 20.0, 5.0
BLADES = 3
rR_data = np.array([.20,.30,.40,.50,.60,.70,.80,.90,1.00])
chord_data = np.array([10.7,15.0,18.2,21.4,23.5,23.5,21.4,16.1,4.3])
rR = np.array([.185,.20,.25,.30,.40,.50,.60,.70,.80,.90,.96,.992])
chord = np.interp(rR, rR_data, chord_data, left=9.4, right=4.3)
chord[0], chord[-2], chord[-1] = 9.2, 9.0, 3.2
radii = rR * R

def naca4_closed(n=64, m=.035, p=.42, t=.12):
    beta = np.linspace(0., math.pi, n//2 + 1)
    x = .5*(1.-np.cos(beta))
    yt = 5*t*(.2969*np.sqrt(np.maximum(x,1e-12))-.1260*x-.3516*x*x+.2843*x**3-.1015*x**4)
    yc=np.zeros_like(x); dy=np.zeros_like(x); mask=x<p
    yc[mask]=m/p**2*(2*p*x[mask]-x[mask]**2); dy[mask]=2*m/p**2*(p-x[mask])
    yc[~mask]=m/(1-p)**2*((1-2*p)+2*p*x[~mask]-x[~mask]**2)
    dy[~mask]=2*m/(1-p)**2*(p-x[~mask])
    th=np.arctan(dy)
    xu=x-yt*np.sin(th); yu=yc+yt*np.cos(th)
    xl=x+yt*np.sin(th); yl=yc-yt*np.cos(th)
    pts=np.vstack([np.column_stack([xu[::-1],yu[::-1]]), np.column_stack([xl[1:],yl[1:]])])
    pts[0]=[1.,0.]; pts[-1]=[1.,0.]
    return pts[:-1]

def blade_data(azimuth_deg):
    theta=math.radians(azimuth_deg)
    er=np.array([math.cos(theta), math.sin(theta), 0.])
    et=np.array([-math.sin(theta), math.cos(theta), 0.])
    ez=np.array([0.,0.,1.]); rings=[]
    for r,c,rr in zip(radii,chord,rR):
        bp=math.atan(PITCH/(2*math.pi*r))
        dc=math.cos(bp)*et+math.sin(bp)*ez
        dn=-math.sin(bp)*et+math.cos(bp)*ez
        tr=np.interp(rr,[.185,.40,.70,1.0],[.19,.145,.105,.065])
        mc=np.interp(rr,[.185,.50,1.0],[.025,.035,.020])
        prof=naca4_closed(m=mc,p=.42,t=tr)
        center=r*er+(-.55*rr**2)*et+(.20*rr**2)*ez
        rings.append(np.asarray([center+(x-.35)*c*dc+y*c*dn for x,y in prof]))
    n=len(rings[0]); verts=np.vstack(rings); faces=[]
    for i in range(len(rings)-1):
        a=i*n; b=(i+1)*n
        for j in range(n):
            k=(j+1)%n
            faces.extend([[a+j,b+j,b+k],[a+j,b+k,a+k]])
    root=len(verts); verts=np.vstack([verts,rings[0].mean(axis=0)])
    for j in range(n): faces.append([root,(j+1)%n,j])
    tip=len(verts); verts=np.vstack([verts,rings[-1].mean(axis=0)]); base=(len(rings)-1)*n
    for j in range(n): faces.append([tip,base+j,base+(j+1)%n])
    return verts.tolist(),faces

def hub_data(sections=128):
    ro,ri=HUB_D/2.,BORE_D/2.; z0,z1=-HUB_LEN/2.,HUB_LEN/2.
    ang=np.linspace(0,2*math.pi,sections,endpoint=False)
    o0=np.column_stack([ro*np.cos(ang),ro*np.sin(ang),np.full(sections,z0)])
    o1=np.column_stack([ro*np.cos(ang),ro*np.sin(ang),np.full(sections,z1)])
    i0=np.column_stack([ri*np.cos(ang),ri*np.sin(ang),np.full(sections,z0)])
    i1=np.column_stack([ri*np.cos(ang),ri*np.sin(ang),np.full(sections,z1)])
    v=np.vstack([o0,o1,i0,i1]); f=[]; a,b,c,d=0,sections,2*sections,3*sections
    for j in range(sections):
        k=(j+1)%sections
        f.extend([[a+j,a+k,b+k],[a+j,b+k,b+j], [c+j,d+k,c+k],[c+j,d+j,d+k],
                  [b+j,b+k,d+k],[b+j,d+k,d+j], [a+j,c+k,a+k],[a+j,c+j,c+k]])
    return v.tolist(),f

def mesh_from_data(vertices,faces):
    mesh=rhino3dm.Mesh()
    for x,y,z in vertices:
        try: mesh.Vertices.Add(float(x),float(y),float(z))
        except TypeError: mesh.Vertices.Add(rhino3dm.Point3f(float(x),float(y),float(z)))
    for f in faces: mesh.Faces.AddFace(int(f[0]),int(f[1]),int(f[2]))
    try: mesh.Normals.ComputeNormals()
    except Exception: pass
    try: mesh.Compact()
    except Exception: pass
    return mesh

def main():
    doc=rhino3dm.File3dm()
    try: doc.Settings.ModelUnitSystem=rhino3dm.UnitSystem.Millimeters
    except Exception: pass
    layer_idx={}
    for name in ("NUCLEO","PALAS"):
        layer=rhino3dm.Layer(); layer.Name=name; layer_idx[name]=doc.Layers.Add(layer)
    components=[("Nucleo_D16_L20_Bore5",*hub_data())]
    components += [(f"Pala_{i+1}",*blade_data(i*120.)) for i in range(BLADES)]
    total_v=total_f=0
    for name,v,f in components:
        attr=rhino3dm.ObjectAttributes(); attr.Name=name
        attr.LayerIndex=layer_idx["NUCLEO" if name.startswith("Nucleo") else "PALAS"]
        doc.Objects.AddMesh(mesh_from_data(v,f),attr); total_v+=len(v); total_f+=len(f)
    try:
        for k,v in {
            "Descripcion":"Helice marina RH, 3 palas, modelo preliminar para catamaran",
            "Diametro_mm":"80","Paso_mm":"112","P_D":"1.40","N_paletas":"3",
            "Diametro_nucleo_mm":"16","Alojamiento_eje_mm":"5","AE_A0":"0.35",
            "Advertencia":"Validar hidrodinamica, resistencia y cavitacion antes de fabricar"
        }.items(): doc.Strings.Set(k,v)
    except Exception: pass
    if not doc.Write(OUT,8): raise RuntimeError("No se pudo escribir el 3DM")
    check=rhino3dm.File3dm.Read(OUT)
    if check is None or len(check.Objects)!=4: raise RuntimeError("Verificacion de lectura fallida")
    size=os.path.getsize(OUT); sha=hashlib.sha256(open(OUT,"rb").read()).hexdigest()
    with open(VERIFY,"w",encoding="utf-8") as fh:
        fh.write("VERIFICACION 3DM\n")
        fh.write(f"Archivo: {OUT}\nFormato: Rhino 3DM v8\nObjetos: {len(check.Objects)}\n")
        fh.write(f"Vertices: {total_v}\nCaras: {total_f}\nTamano_bytes: {size}\nSHA256: {sha}\n")
        fh.write("Unidades: milimetros\nComponentes: nucleo + 3 palas separadas\n")
        fh.write("Modelo preliminar de malla; validar antes de fabricar.\n")
    print(open(VERIFY,encoding="utf-8").read())
if __name__=="__main__": main()

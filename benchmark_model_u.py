
# -*- coding: mbcs -*-
#
# Abaqus/CAE Release 2021 replay file
# Internal Version: 2020_03_06-16.50.37 167380
# Run by Dobles on Tue Mar 22 17:46:19 2022
#

# from driverUtils import executeOnCaeGraphicsStartup
# executeOnCaeGraphicsStartup()
#: Executing "onCaeGraphicsStartup()" in the site directory ...

#
import os
os.chdir(r"")

from abaqus import *
from abaqusConstants import *

from caeModules import *
from driverUtils import executeOnCaeStartup

import math
import numpy as np
import numpy.linalg as npl
import sympy as sp
from numpy.linalg import svd


#Display prefrences

executeOnCaeStartup()


################################################
W = 60  # mm
ac = 0.5*W
B = 0.5*ac
h = 0.5*W
sm_s= 0.05*W
big_s= 0.1*W

 
K1=1
K2=0
K3=0
Ki=0
Kii=0
Kiii=0

###material:

#+45

E11_1=138e3
E22_1=9.7e3
E33_1=9.7e3

v23_1=0.46
v13_1=0.32
v12_1=0.32
#v12_1=v21_1*E11_1/E22_1

G23_1=E22_1/(2*(1+v23_1))
G13_1=4.6e3
G12_1=4.6e3

theta1=np.pi/4
theta1_ab=45


v21_1=v12_1*E22_1/E11_1; v31_1=v13_1*E33_1/E11_1; v32_1=v23_1*E33_1/E22_1


#-45

E11_2=138e3
E22_2=9.7e3
E33_2=9.7e3

v23_2=0.46
v13_2=0.32
v12_2=0.32
#v12_2=v21_2*E11_2/E22_2

G23_2=E22_2/(2*(1+v23_2))
G13_2=4.6e3
G12_2=4.6e3

theta2=-np.pi/4
theta2_ab=-45

v21_2=v12_2*E22_2/E11_2; v31_2=v13_2*E33_2/E11_2; v32_2=v23_2*E33_2/E22_2

################################################ 
num=25      #Number of seed for crack tip edges
el_size=sm_s/num
delta=0.01*el_size
Bnum=40 #0.8*num #Number of seed along z (B), dont go less than 0.5num
################################################


###########ORDER OF S IS CHANGED FOR ABAQUS###############


def S_mat_ab (E11, E22, E33, G23, G13, G12, v23, v13, v12, v32, v31, v21):
  S=np.array([[1/E11,   -v21/E22,  -v31/E33,  0,    0,       0],
  [-v12/E11, 1/E22,   -v32/E33,   0,    0,       0],
  [-v13/E11, -v23/E22,  1/E33,    0,    0,       0],
  [0,           0,        0,   1/(G12), 0,       0],
  [0,           0,        0,      0,  1/(G13),   0],
  [0,           0,        0,      0,    0, 1/(G23)]])

  return (S)

S1_ab= S_mat_ab(E11_1, E22_1, E33_1, G23_1, G13_1, G12_1, v23_1, v13_1, v12_1, v32_1, v31_1, v21_1)
S2_ab= S_mat_ab(E11_2, E22_2, E33_2, G23_2, G13_2, G12_2, v23_2, v13_2, v12_2, v32_2, v31_2, v21_2)

###rotation of S:
def rotate_mat_x2 (theta, S):
  m=np.cos(theta)
  n=np.sin(theta)

  K=np.array([[m**2,0,n**2,0,2*m*n,0],[0,1,0,0,0,0],[n**2,0,m**2,0,-2*m*n,0],[0,0,0,m,0,-n],[-m*n,0,m*n,0,m**2-n**2,0],[0,0,0,n,0,m]])
  K_inv=npl.inv(K)

  ks=np.matmul(np.transpose(K_inv), S)
  Sr=np.matmul(ks, K_inv)
  return (Sr)
#S1_ab=rotate_mat_x2(theta1, S1_ab)
#S2_ab=rotate_mat_x2(theta2, S2_ab)

C1_ab= npl.inv(S1_ab)
C2_ab= npl.inv(S2_ab)

#Engineering constants are from the form of : ((D1111, 
                                               #D1122, D2222, 
                                               #D1133, D2233, D3333,
                                               #D1112, D2212, D3312, D1212, 
                                               #D1113, D2213, D3313, D1213, D1313, 
                                               #D1123, D2223, D3323, D1223, D1323, D2323), )
                                               
                                               
            # D1111 D1122   D1133   D1112   D1113   D1123                    
            #       D2222   D2233   D2212   D2213   D2223 
    #D=C=   #               D3333   D3312   D3313   D3323
            #                       D1212   D1213   D1223
            #       SYM                     D1313   D1323
            #                                       D2323
TOP_mat= ((C1_ab[0][0], C1_ab[0][1], C1_ab[1][1], C1_ab[0][2], C1_ab[1][2], C1_ab[2][2], C1_ab[0][3], C1_ab[1][3], C1_ab[2][3], C1_ab[3][3], C1_ab[0][4], C1_ab[1][4], C1_ab[2][4], C1_ab[3][4], C1_ab[4][4], C1_ab[0][5], C1_ab[1][5], C1_ab[2][5], C1_ab[3][5], C1_ab[4][5], C1_ab[5][5] ),)
BOTTOM_mat= ((C2_ab[0][0], C2_ab[0][1], C2_ab[1][1], C2_ab[0][2], C2_ab[1][2], C2_ab[2][2], C2_ab[0][3], C2_ab[1][3], C2_ab[2][3], C2_ab[3][3], C2_ab[0][4], C2_ab[1][4], C2_ab[2][4], C2_ab[3][4], C2_ab[4][4], C2_ab[0][5], C2_ab[1][5], C2_ab[2][5], C2_ab[3][5], C2_ab[4][5], C2_ab[5][5] ),)


s = mdb.models['Model-1'].ConstrainedSketch(name='__profile__', 
    sheetSize=200.0)
g, v, d, c = s.geometry, s.vertices, s.dimensions, s.constraints
s.setPrimaryObject(option=STANDALONE)
s.rectangle(point1=(-ac, -h), point2=((W-ac), h))
p = mdb.models['Model-1'].Part(name='Part-1', dimensionality=THREE_D, 
    type=DEFORMABLE_BODY)
p = mdb.models['Model-1'].parts['Part-1']
p.BaseSolidExtrude(sketch=s, depth=B)
s.unsetPrimaryObject()
p = mdb.models['Model-1'].parts['Part-1']
session.viewports['Viewport: 1'].setValues(displayedObject=p)
del mdb.models['Model-1'].sketches['__profile__']

session.viewports['Viewport: 1'].partDisplay.geometryOptions.setValues(
    referenceRepresentation=ON)
session.viewports['Viewport: 1'].partDisplay.geometryOptions.setValues(
    datumPlanes=OFF)
session.viewports['Viewport: 1'].setValues(displayedObject=p)
session.viewports['Viewport: 1'].partDisplay.geometryOptions.setValues(
    datumAxes=OFF)
session.journalOptions.setValues(replayGeometry=INDEX)

p = mdb.models['Model-1'].parts['Part-1']
f, e, d1 = p.faces, p.edges, p.datums
t = p.MakeSketchTransform(sketchPlane=f[4], sketchUpEdge=e[7], 
    sketchPlaneSide=SIDE1, origin=(0.0, 0.0, B))
s1 = mdb.models['Model-1'].ConstrainedSketch(name='__profile__', 
    sheetSize=403.23, gridSpacing=10.08, transform=t)
g, v, d, c = s1.geometry, s1.vertices, s1.dimensions, s1.constraints
s1.setPrimaryObject(option=SUPERIMPOSE)
p = mdb.models['Model-1'].parts['Part-1']
p.projectReferencesOntoSketch(sketch=s1, filter=COPLANAR_EDGES)

  
# #mid line interface

s1.Line(point1=(-ac,0), point2=(W-ac,0))
s1.Line(point1=(0,-h), point2=(0,h))
# ####
s1.rectangle(point1=(sm_s, sm_s), point2=(-sm_s, -sm_s))  # Small rectangle
s1.rectangle(point1=(W-ac, big_s), point2=(-ac, -big_s))  # Large rectangle
s1.rectangle(point1=(big_s, h), point2=(-big_s, -h))
s1.Line(point1=(sm_s, sm_s), point2=(big_s, big_s))  # Diagonal lines
s1.Line(point1=(-sm_s, -sm_s), point2=(-big_s, -big_s))
s1.Line(point1=(-sm_s, sm_s), point2=(-big_s, big_s))
s1.Line(point1=(sm_s, -sm_s), point2=(big_s, -big_s))
#### 

p = mdb.models['Model-1'].parts['Part-1']
f = p.faces
pickedFaces = f[4:5]#.getSequenceFromMask(mask=('[#10 ]', ), )
e1, d2 = p.edges, p.datums
p.PartitionFaceBySketch(sketchUpEdge=e1[7], faces=pickedFaces, sketch=s1)
s1.unsetPrimaryObject()
del mdb.models['Model-1'].sketches['__profile__']





   
    
def Datum_plane(plane,offset):
    p = mdb.models['Model-1'].parts['Part-1']
    p.DatumPlaneByPrincipalPlane(principalPlane=plane, offset=offset)
    datumid=p.DatumPlaneByPrincipalPlane(principalPlane=plane, offset=offset).id
    return datumid
    
#Defining crack tip planes   
    
crack_plane=Datum_plane(YZPLANE,0)   
behind_ct=Datum_plane(YZPLANE,-big_s)
ahead_ct=Datum_plane(YZPLANE,big_s)
above_ct=Datum_plane(XZPLANE,big_s)
below_ct=Datum_plane(XZPLANE,-big_s)
interface_plane=Datum_plane(XZPLANE,0)

#Hiding datum planes.
session.viewports['Viewport: 1'].assemblyDisplay.geometryOptions.setValues(
    datumPlanes=OFF)
    
#Face partiton by datum plane

def partition_by_datum_plane(plane_name):
    p = mdb.models['Model-1'].parts['Part-1']
    f = p.faces
    pickedFaces = f[:]
    d = p.datums
    p.PartitionFaceByDatumPlane(datumPlane=p.datums[plane_name], faces=pickedFaces)

partition_by_datum_plane(crack_plane)
partition_by_datum_plane(behind_ct)
partition_by_datum_plane(ahead_ct)
partition_by_datum_plane(above_ct)
partition_by_datum_plane(below_ct)
partition_by_datum_plane(interface_plane)  

# # cell partitioning:
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[0:1]
e = p.edges
pickedEdges =(e[70], e[73], e[86], e[96], e[100], e[107])
p.PartitionCellBySweepEdge(sweepPath=e[66], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[1:2]
e1 = p.edges
pickedEdges =(e1[94], e1[104], e1[105])
p.PartitionCellBySweepEdge(sweepPath=e1[11], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[1:2]
e = p.edges
pickedEdges =(e[80], e[93], e[94])
p.PartitionCellBySweepEdge(sweepPath=e[76], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[3:4]
e = p.edges
pickedEdges =(e[99], e[108])
p.PartitionCellBySweepEdge(sweepPath=e[22], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[3:4]
e1 = p.edges
pickedEdges =(e1[93], e1[104])
p.PartitionCellBySweepEdge(sweepPath=e1[82], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[3:4]
e = p.edges
pickedEdges =(e[91], e[93])
p.PartitionCellBySweepEdge(sweepPath=e[12], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[3:4]
e = p.edges
pickedEdges =(e[88], e[90])
p.PartitionCellBySweepEdge(sweepPath=e[26], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[3:4]
e1 = p.edges
pickedEdges =(e1[110], )
p.PartitionCellBySweepEdge(sweepPath=e1[19], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[7:8]
e = p.edges
pickedEdges =(e[101], )
p.PartitionCellBySweepEdge(sweepPath=e[26], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[7:8]
e1 = p.edges
pickedEdges =(e1[107], )
p.PartitionCellBySweepEdge(sweepPath=e1[40], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[7:8]
e = p.edges
pickedEdges =(e[99], )
p.PartitionCellBySweepEdge(sweepPath=e[15], cells=pickedCells, 
    edges=pickedEdges) 
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[7:8]
e = p.edges
pickedEdges =(e[43], e[48], e[118], e[119])
p.PartitionCellBySweepEdge(sweepPath=e[41], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[0:1]
e1 = p.edges
pickedEdges =(e1[124], )
p.PartitionCellBySweepEdge(sweepPath=e1[5], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[12:13]
e = p.edges
pickedEdges =(e[16], e[57], e[125], e[126])
p.PartitionCellBySweepEdge(sweepPath=e[35], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[0:1]
e1 = p.edges
pickedEdges =(e1[129], )
p.PartitionCellBySweepEdge(sweepPath=e1[5], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[13:14]
e = p.edges
pickedEdges =(e[41], e[74], e[129], e[133])
p.PartitionCellBySweepEdge(sweepPath=e[40], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[14:15]
e1 = p.edges
pickedEdges =(e1[133], )
p.PartitionCellBySweepEdge(sweepPath=e1[68], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[14:15]
e = p.edges
pickedEdges =(e[72], e[86], e[130], e[131])
p.PartitionCellBySweepEdge(sweepPath=e[46], cells=pickedCells, 
    edges=pickedEdges)
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
pickedCells = c[0:1]
e1 = p.edges
pickedEdges =(e1[139], )
p.PartitionCellBySweepEdge(sweepPath=e1[53], cells=pickedCells, 
    edges=pickedEdges)
    

#Hiding datum planes.
session.viewports['Viewport: 1'].assemblyDisplay.geometryOptions.setValues(
    datumPlanes=OFF)



#Material creation function

a = mdb.models['Model-1'].rootAssembly

def Mat_Create(model,name_and_orientation,constants):
    mdb.models[model].Material(name=name_and_orientation)
    mdb.models[model].materials[name_and_orientation].Elastic(type=ANISOTROPIC, table=constants)

Mat_Create('Model-1','Top_mat',TOP_mat)
Mat_Create('Model-1','Bottom_mat',BOTTOM_mat)

# assign material orientation
##top
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
cells = c[4:8]+c[10:12]+c[14:16]+c[18:20]
region = regionToolset.Region(cells=cells)
orientation=None
mdb.models['Model-1'].parts['Part-1'].MaterialOrientation(region=region, 
orientationType=SYSTEM, axis=AXIS_2, localCsys=orientation, fieldName='', 
additionalRotationType=ROTATION_ANGLE, additionalRotationField='', 
angle=theta1_ab, stackDirection=STACK_3)

##bot
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
cells = c[0:4]+c[8:10]+c[12:14]+c[16:18]
region = regionToolset.Region(cells=cells)
orientation=None
mdb.models['Model-1'].parts['Part-1'].MaterialOrientation(region=region, 
orientationType=SYSTEM, axis=AXIS_2, localCsys=orientation, fieldName='', 
additionalRotationType=ROTATION_ANGLE, additionalRotationField='', 
angle=theta2_ab, stackDirection=STACK_3)

#create sections:

p = mdb.models['Model-1'].parts['Part-1']
session.viewports['Viewport: 1'].setValues(displayedObject=p)
mdb.models['Model-1'].HomogeneousSolidSection(name='Top_mat', 
    material='Top_mat', thickness=None)
    
p = mdb.models['Model-1'].parts['Part-1']
session.viewports['Viewport: 1'].setValues(displayedObject=p)
mdb.models['Model-1'].HomogeneousSolidSection(name='Bottom_mat', 
    material='Bottom_mat', thickness=None)
    
# # assign sections:  

p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
cells = c[4:8]+c[10:12]+c[14:16]+c[18:20]
region = p.Set(cells=cells, name='Set-2')
p = mdb.models['Model-1'].parts['Part-1']
p.SectionAssignment(region=region, sectionName='Top_mat', offset=0.0, 
    offsetType=MIDDLE_SURFACE, offsetField='', 
    thicknessAssignment=FROM_SECTION)
    
p = mdb.models['Model-1'].parts['Part-1']
c = p.cells
cells = c[0:4]+c[8:10]+c[12:14]+c[16:18]
region = p.Set(cells=cells, name='Set-3')
p = mdb.models['Model-1'].parts['Part-1']
p.SectionAssignment(region=region, sectionName='Bottom_mat', offset=0.0, 
    offsetType=MIDDLE_SURFACE, offsetField='', 
    thicknessAssignment=FROM_SECTION)

#Create instance 

a1 = mdb.models['Model-1'].rootAssembly
p = mdb.models['Model-1'].parts['Part-1']
a1.Instance(name='Part-1-1', part=p, dependent=OFF)

session.viewports['Viewport: 1'].setValues(displayedObject=a1)
session.viewports['Viewport: 1'].assemblyDisplay.geometryOptions.setValues(
    datumAxes=OFF)
  
  
#assign seam

pickedfaces = mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].faces.findAt(((-ac/2,0.0,B/2),),((-(0.5*big_s),0.0,B/2),),((-(sm_s)/2,0.0,B/2),))
region = a.Set(faces=pickedfaces, name='Set-1')
mdb.models['Model-1'].rootAssembly.engineeringFeatures.assignSeam(regions=region)


a = mdb.models['Model-1'].rootAssembly
e1 = a.instances['Part-1-1'].edges
edges1=e1.findAt(((0,0,B/2),))
crackFront = regionToolset.Region(edges=edges1)
a = mdb.models['Model-1'].rootAssembly
e1 = a.instances['Part-1-1'].edges
edges1=e1.findAt(((0,0,B/2),))
crackTip = regionToolset.Region(edges=edges1)
a.engineeringFeatures.ContourIntegral(name='Crack-1', symmetric=OFF, 
    crackFront=crackFront, crackTip=crackTip, 
    extensionDirectionMethod=Q_VECTORS, qVectors=(((0.0, 0.0, 0.0), (1.0, 0.0, 
    0.0)), ), midNodePosition=0.5, collapsedElementAtTip=NONE)
 

def edges_set_through_h(x,z,setname):
    set=[]
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((x,big_s,z),))
    set.append(edge)

    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((x,-big_s,z),))
    set.append(edge)
    
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((x,0,z),))
    set.append(edge)
    mdb.models['Model-1'].rootAssembly.Set(edges=set, name=setname)
    
    
def side_edges_set_through_h(x,setname):
    set=[]

    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((x,big_s,0),),((x,big_s,B),))
    set.append(edge)

    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((x,-big_s,0),),((x,-big_s,B),))
    set.append(edge)

    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((x,0,0),),((x,0,B),))
    set.append(edge)
    mdb.models['Model-1'].rootAssembly.Set(edges=set, name=setname)
    

def z_lines_ct(r, setname):
    set=[]
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((r*(W-ac),0,B/2),))
    set.append(edge)
    # edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((0,-r*W,B/2),))
    # set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((0,h,B/2),))
    set.append(edge)
    # edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((-r*W,r*W,B/2),))
    # set.append(edge)
    mdb.models['Model-1'].rootAssembly.Set(edges=set, name=setname)

def xy_lines(r,z,setname):
    set=[]
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((r*W/2,r*W,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((r*W/2,-r*W,z),))
    set.append(edge)    
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((-r*W/2,-r*W,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((-r*W/2,r*W,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((r*W,r*W/2,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((r*W,-r*W/2,z),))
    set.append(edge)    
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((-r*W,-r*W/2,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((-r*W,r*W/2,z),))
    set.append(edge)
    mdb.models['Model-1'].rootAssembly.Set(edges=set, name=setname)

def diag_lines(z, setname):
    set=[]
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((1.5*sm_s,1.5*sm_s,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((1.5*sm_s,-1.5*sm_s,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((-1.5*sm_s,-1.5*sm_s,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((-1.5*sm_s,1.5*sm_s,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((0,1.5*sm_s,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((0,-1.5*sm_s,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((-1.5*sm_s,0,z),))
    set.append(edge)
    edge=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((1.5*sm_s,0,z),))
    set.append(edge)
    mdb.models['Model-1'].rootAssembly.Set(edges=set, name=setname)

crack_line=mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].edges.findAt(((0,0,B/2),))
mdb.models['Model-1'].rootAssembly.Set(edges=crack_line, name="crack_line")    
    
#z_lines_ct(0.1, "b_z_lines_ct")
z_lines_ct(1, "s_z_lines_ct")
xy_lines(big_s/W,0, "b_back_rec")
xy_lines(sm_s/W,0, "s_back_rec")
xy_lines(big_s/W,B, "b_front_rec")
xy_lines(sm_s/W,B, "s_front_rec")
diag_lines(B, "f_diag_lines")
diag_lines(0, "b_diag_lines")

#Seed a set of edges:



def seeding_edges(edge_set,num_el,con):
    a = mdb.models['Model-1'].rootAssembly
    pickedEdges = mdb.models['Model-1'].rootAssembly.allSets[edge_set].edges
    a.seedEdgeByNumber(edges=pickedEdges, number=int(num_el), constraint=con)

def seed_side_edges_bias(edge_1, num, bias, ratio, direction):
    a = mdb.models['Model-1'].rootAssembly
    edges_set=mdb.models['Model-1'].rootAssembly.allSets[edge_1].edges[:]
    
    if bias == SINGLE:
        if direction == 1:
            pickedEdges1 = edges_set[2:3]+edges_set[4:5]+edges_set[6:8]
            pickedEdges2 = edges_set[0:2]+edges_set[3:4]+edges_set[5:6]#+edges_set[3:4]+edges_set[4:5]+edges_set[5:6]+edges_set[6:7]
            a.seedEdgeByBias(biasMethod=bias, end1Edges=pickedEdges1, 
                end2Edges=pickedEdges2, ratio=ratio, number=num, constraint=FINER)
        elif direction == 2:
            pickedEdges1 = edges_set[0:6]#+edges_set[3:4]+edges_set[5:6]#+edges_set[2:3]+edges_set[4:8]
            pickedEdges2 = edges_set[6:8]#+edges_set[4:5]+edges_set[6:8]#+edges_set[3:4]#+edges_set[3:4]+edges_set[4:5]+edges_set[5:6]+edges_set[6:7]
            a.seedEdgeByBias(biasMethod=bias, end1Edges=pickedEdges1, 
                end2Edges=pickedEdges2, ratio=ratio, number=num, constraint=FINER)
    elif bias ==  DOUBLE:
        a.seedEdgeByBias(biasMethod=bias, endEdges=edges_set, ratio=ratio, number=num, constraint=FINER)

seed_side_edges_bias('b_diag_lines', num/3, SINGLE, num/10, 1) 
seed_side_edges_bias('f_diag_lines', num/3, SINGLE, num/10, 2)    
# #seeding crack front:


seeding_edges('s_z_lines_ct', Bnum,FINER)
seeding_edges('s_back_rec', num,FIXED)
seeding_edges('s_front_rec',num,FIXED)
seeding_edges('b_back_rec',num,FIXED)
seeding_edges('b_front_rec',num,FIXED)

#Mesh part

elemType1 = mesh.ElemType(elemCode=C3D20, elemLibrary=STANDARD)
elemType2 = mesh.ElemType(elemCode=C3D15, elemLibrary=STANDARD)
elemType3 = mesh.ElemType(elemCode=C3D10, elemLibrary=STANDARD)
c1 = mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].cells
cells1 = c1[:]
pickedRegions =(cells1, )
a.setElementType(regions=pickedRegions, elemTypes=(elemType1, elemType2, 
    elemType3))
    
a = mdb.models['Model-1'].rootAssembly
partInstances =(a.instances['Part-1-1'], )
a.seedPartInstance(regions=partInstances, size=5.0, deviationFactor=0.1, 
    minSizeFactor=0.1)
a = mdb.models['Model-1'].rootAssembly
partInstances =(a.instances['Part-1-1'], )
a.generateMesh(regions=partInstances,)

#Create a static step

mdb.models['Model-1'].StaticStep(name='Step-1', previous='Initial')
session.viewports['Viewport: 1'].assemblyDisplay.setValues(step='Step-1')

#create node sets function:

def create_node_set(x1, y1, x2, y2, set_name, Bnum, delta, el_size):
    nodes = []    
    for i in range(int(Bnum)):
        node = mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].nodes.getByBoundingBox(
            x1 - delta, y1 - delta, el_size * (0.5 + i) - delta,
            x2 + delta, y2 + delta, el_size * (0.5 + i) + delta
        )
        nodes.append(node)

    for i in range(-1, int(Bnum) + 1):
        node = mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].nodes.getByBoundingBox(
            x1 - delta, y1 - delta, el_size * (1 + i) - delta,
            x2 + delta, y2 + delta, el_size * (1 + i) + delta
        )
        nodes.append(node)

        node = mdb.models['Model-1'].rootAssembly.Set(nodes=nodes, name=set_name)


create_node_set(0,h, 0, h, 'ex_disp_nodes', Bnum, delta, el_size)


create_node_set(0,0, (sm_s-2*delta), 0, 'FORCES', Bnum, delta, el_size)
create_node_set(-sm_s,0,0-2*delta,0, 'crack_nodes', Bnum, delta, el_size)
#VCCT - UPPER_NODES SET

upper_nodes_vcct=[]
for i in range(int(Bnum)):
    node = mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].nodes.getByBoundingBox(-sm_s-delta,0,el_size*(0.5+i)-delta,0-delta,0+delta,el_size*(0.5+i)+delta)
    upper_nodes_vcct.append(node)
for i in range(-1,int(Bnum)+1):
    node = mdb.models['Model-1'].rootAssembly.instances['Part-1-1'].nodes.getByBoundingBox(-sm_s-delta,0,el_size*(1+i)-delta,0-delta,0+delta,el_size*(1+i)+delta)
    upper_nodes_vcct.append(node)    
    mdb.models['Model-1'].rootAssembly.Set(nodes=upper_nodes_vcct, name='UPPER_NODES') 



############   
#node sets:



mdb.models['Model-1'].HistoryOutputRequest(name='J_int', 
    createStepName='Step-1', contourIntegral='Crack-1', sectionPoints=DEFAULT, 
    rebar=EXCLUDE, numberOfContours=6)

mdb.models['Model-1'].fieldOutputRequests['F-Output-1'].setValues(variables=(
    'S', 'PE', 'PEEQ', 'PEMAG', 'LE', 'U', 'RF', 'CF', 'NFORC', 'CSTRESS', 
    'CDISP'))
#############################################################

###compliance matrix:
def S_mat (E11, E22, E33, G23, G13, G12, v23, v13, v12, v32, v31, v21):
  S=np.array([[1/E11,   -v21/E22,  -v31/E33,  0,    0,       0],
  [-v12/E11, 1/E22,   -v32/E33,   0,    0,       0],
  [-v13/E11, -v23/E22,  1/E33,    0,    0,       0],
  [0,           0,        0,   1/(G23), 0,       0],
  [0,           0,        0,      0,  1/(G13),   0],
  [0,           0,        0,      0,    0, 1/(G12)]])

  return (S)

S1= S_mat(E11_1, E22_1, E33_1, G23_1, G13_1, G12_1, v23_1, v13_1, v12_1, v32_1, v31_1, v21_1)
S2= S_mat(E11_2, E22_2, E33_2, G23_2, G13_2, G12_2, v23_2, v13_2, v12_2, v32_2, v31_2, v21_2)

###rotation of S:
def rotate_mat_x2 (theta, S):
  m=np.cos(theta)
  n=np.sin(theta)

  K=np.array([[m**2,0,n**2,0,2*m*n,0],[0,1,0,0,0,0],[n**2,0,m**2,0,-2*m*n,0],[0,0,0,m,0,-n],[-m*n,0,m*n,0,m**2-n**2,0],[0,0,0,n,0,m]])
  K_inv=npl.inv(K)

  ks=np.matmul(np.transpose(K_inv), S)
  Sr=np.matmul(ks, K_inv)
  return (Sr)
S1=rotate_mat_x2(theta1, S1)
S2=rotate_mat_x2(theta2, S2)

###reduce matrix S:
def reduce_matrix (S):
  St= np.zeros((6, 6), dtype=float)
  for i in range(6):
          for j in range(6):
              St[i][j] = S[i][j] - (S[i][2] * S[2][j]) / S[2][2]
  return (St)
St1= reduce_matrix(S1)
St2= reduce_matrix(S2)

###eigenvalues:
def eig_calc_ex (St):
  p1=np.sqrt((-(2*St[0][1] + St[5][5]) - np.sqrt((2*St[0][1] + St[5][5])**2 - 4*St[0][0]*St[1][1]+0j)+0j) / (2*St[0][0])+0j)
  p2=np.sqrt((-(2*St[0][1] + St[5][5]) + np.sqrt((2*St[0][1] + St[5][5])**2 - 4*St[0][0]*St[1][1]+0j)+0j) / (2*St[0][0])+0j)
  p3=(-(2*St[3][4]) + np.sqrt((2*St[3][4])**2 - 4*St[4][4]*St[3][3]+0j)) / (2*St[4][4])

  p=[p1,p2,p3]
  return (p)

def eig_calc1 (St):
  p=sp.symbols('p')
  l2=St[4][4]*p**2-2*St[3][4]*p+St[3][3]
  l3=St[0][4]*p**3-(St[0][3]+St[4][5])*p**2+(St[1][4]+St[3][5])*p-St[1][3]
  l4=St[0][0]*p**4-2*St[0][5]*p**3+(2*St[0][1]+St[5][5])*p**2-2*St[1][5]*p+St[1][1]

  eq=l2*l4-l3*l3
  roots = sp.nroots(eq, n=6)
  #beta is real and positive:
  P = [complex(root.as_real_imag()[0], root.as_real_imag()[1]+1e-15) for root in roots if root.as_real_imag()[1] > 0 ]

  return P

def rearrange_list(p, p_ex):
  rounded_p = [complex(round(x.real, 2), round(x.imag, 2)) for x in p]
  rounded_p_ex = [complex(round(x.real, 2), round(x.imag, 2)) for x in p_ex]
  set_p = set(rounded_p)
  set_p_ex = set(rounded_p_ex)

  if set_p_ex.issubset(set_p):
      p = sorted(p, key=lambda x: rounded_p_ex.index(complex(round(x.real, 2), round(x.imag, 2))))

  return p

p1=eig_calc1(St1)
p2=eig_calc1(St2)

p1ex=eig_calc_ex(St1)
p2ex=eig_calc_ex(St2)

p1=rearrange_list(p1,p1ex)
p2=rearrange_list(p2,p2ex)

###lambda of eigenvalues:
def lambda_calc (St, p):
  Lam=[0,0,0]
  Lam[0]=-(St[0][4]*p[0]**3-(St[0][3]+St[4][5])*p[0]**2+(St[1][4]+St[3][5])*p[0]-St[1][3])/(St[4][4]*p[0]**2-2*St[3][4]*p[0]+St[3][3])
  Lam[1]=-(St[0][4]*p[1]**3-(St[0][3]+St[4][5])*p[1]**2+(St[1][4]+St[3][5])*p[1]-St[1][3])/(St[4][4]*p[1]**2-2*St[3][4]*p[1]+St[3][3])
  Lam[2]=-(St[0][4]*p[2]**3-(St[0][3]+St[4][5])*p[2]**2+(St[1][4]+St[3][5])*p[2]-St[1][3])/(St[0][0]*p[2]**4-2*St[0][5]*p[2]**3+(2*St[0][1]+St[5][5])*p[2]**2-2*St[1][5]*p[2]+St[1][1])
  return (Lam)
Lam1=lambda_calc(St1, p1)
Lam2=lambda_calc(St2, p2)


###xi and eta:
def xi_eta (St, p, Lam):
  xi = [[0 for _ in range(3)] for _ in range(6)]
  for i in range(6):
      for j in range(3):
          xi[i][j] = p[j]**2 * St[i][0] - p[j] * St[i][5] + St[i][1] + Lam[j] * (p[j] * St[i][4] - St[i][3])

  eta = [0 for _ in range (6)]
  for i in range (6):
    eta[i]=Lam[2]*(p[2]**2*St[i][0]-p[2]*St[i][5]+St[i][1])+(p[2]*St[i][4]-St[i][3])
  return (xi, eta)

xi1=xi_eta(St1, p1, Lam1)[0]
eta1=xi_eta(St1, p1, Lam1)[1]

xi2=xi_eta(St2, p2, Lam2)[0]
eta2=xi_eta(St2, p2, Lam2)[1]

###A and B matrices:
def mat_A (xi, eta, p):
  A = [[1*xi[0][0], 1*xi[0][1], 1*eta[0]],
      [1*xi[1][0]/p[0], 1*xi[1][1]/p[1], 1*eta[1]/p[2]],
      [1*xi[3][0]/p[0], 1*xi[3][1]/p[1], 1*eta[3]/p[2]]]
  return (A)

def mat_B (Lam, p):
  B = [[-1*p[0], -1*p[1], -1*p[2]*Lam[2]],
      [1, 1, 1*Lam[2]],
      [-1*Lam[0], -1*Lam[1], -1]]
  return (B)

A1=mat_A(xi1,eta1,p1)
B1=mat_B(Lam1,p1)

A2=mat_A(xi2,eta2,p2)
B2=mat_B(Lam2,p2)

### inverse A and B matrices:
def mats_AB (A,B):
  B_inv= npl.inv(B)
  AB_inv= np.matmul(A, B_inv)
  return(B_inv, AB_inv)

B1_inv=mats_AB(A1,B1)[0]
AB1_inv=mats_AB(A1,B1)[1]

B2_inv=mats_AB(A2,B2)[0]
AB2_inv=mats_AB(A2,B2)[1]

###S and L matrices:
def mats_SL (AB_inv):
  SL_inv=np.zeros((3, 3), dtype=float)
  L_inv=np.zeros((3, 3), dtype=float)
  for i in range (3):
    for j in range (3):
      SL_inv[i][j]=-AB_inv[i][j].real

  for i in range (3):
    for j in range (3):
      L_inv[i][j]=-AB_inv[i][j].imag
  return (SL_inv, L_inv)

SL1_inv=mats_SL(AB1_inv)[0]
L1_inv=mats_SL(AB1_inv)[1]

SL2_inv=mats_SL(AB2_inv)[0]
L2_inv=mats_SL(AB2_inv)[1]

###D and W matrices:
DD = np.array(L1_inv)+ np.array(L2_inv) #DD=D
Dinv=npl.inv(DD)
W = np.array(SL1_inv) - np.array(SL2_inv)
Sw=np.matmul(Dinv,W)

###eps and beta:
beta=np.sqrt(-0.5*np.trace(np.matmul(Sw,Sw)))
eps=(1/(2*np.pi))*np.log((1+beta)/(1-beta))

###Omega and Lambda:
omega = (DD[2,2]*W[0,1] + DD[0,2]*W[1,2])/(beta*(DD[0,0]*DD[2,2]-DD[0,2]**2))
lamb = -(DD[0,2]*W[0,1] + DD[0,0]*W[1,2])/(beta*(DD[0,0]*DD[2,2]-DD[0,2]**2))

###delta
delta= [(-0.5+eps*1j), (-0.5-eps*1j), -0.5]

###d vectors
def d_vector(Sw, delta, param=1):

    cot_delta_pi = 1 / np.tan(delta * np.pi)
    I = np.eye(Sw.shape[0])  # Identity matrix of the same size as Sw

    A = Sw - cot_delta_pi * I

    def nullspace(A, atol=1e-13, rtol=0):
        A = np.atleast_2d(A)
        u, s, vh = svd(A)
        tol = max(atol, rtol * s[0])
        nnz = (s >= tol).sum()
        ns = vh[nnz:].conj().T
        return ns

    null_space = nullspace(A)[:, 0]  # Extract the first null space vector

    if null_space[1] != 0:  # Ensure the second component is non-zero
        scale_factor = 1 / null_space[1]
    else:
        scale_factor = 1  # Avoid division by zero

    scaled_null_space = null_space * scale_factor * param

    d = null_space * scale_factor * param  # Multiply by param as requested
    A_null = np.dot(A, null_space)
    A_scaled = np.dot(A, scaled_null_space)

    return d

def dstar_vector(Sw, delta, param=1):

    cot_delta_pi = 1 / np.tan(delta * np.pi)
    I = np.eye(Sw.shape[0])  # Identity matrix of the same size as Sw

    A = Sw - cot_delta_pi * I

    def nullspace(A, atol=1e-13, rtol=0):
        A = np.atleast_2d(A)
        u, s, vh = svd(A)
        tol = max(atol, rtol * s[0])
        nnz = (s >= tol).sum()
        ns = vh[nnz:].conj().T
        return ns

    null_space = nullspace(A)[:, 0]  # Extract the first null space vector

    if null_space[2] != 0:  # Ensure the third component is non-zero
        scale_factor = 1 / null_space[2]
    else:
        scale_factor = 1 / null_space[0] # Avoid division by zero

    scaled_null_space = null_space * scale_factor * param

    d = null_space * scale_factor * param  # Multiply by param as requested
    A_null = np.dot(A, null_space)
    A_scaled = np.dot(A, scaled_null_space)

    return d

###normalised d vectors:
d_n=d_vector(Sw, delta[0])
d_bar_n=d_vector(Sw, delta[1])
d_star_n=dstar_vector(Sw, delta[2])
'''
d_n=(0,0,0)
d_bar_n=(0,0,0)
d_star_n=(1,0,0)
'''
def classify_mode_mixity(d_star):
    """
    Classify the basic mode mixity from the d* vector components.

    Returns one of:
      'k1+k2'  -- in-plane shear dominant  (K_osc = K1 + i*K2)
      'k1+k3'  -- out-of-plane dominant    (K_osc = K1 + i*K3)
      'k2+k3'  -- (degenerate case)
      '5ks'    -- monoclinic coupling: BOTH d*[0] and d*[2] non-zero;
                  requires displacement-ratio test to resolve.
    """
    nonzero = [abs(d_star[c]) > 1e-10 for c in range(3)]
    if     nonzero[0] and not nonzero[1] and not nonzero[2]:
        return 'k1+k3'
    elif not nonzero[0] and     nonzero[1] and not nonzero[2]:
        return 'k2+k3'
    elif not nonzero[0] and not nonzero[1] and     nonzero[2]:
        return 'k1+k2'
    elif    nonzero[0] and not nonzero[1] and     nonzero[2]:
        return '5ks'
    else:
        return '5ks'   # fallback for any other coupled case


def resolve_5ks(DD, W, Omega, Lambda):
    """
    For the monoclinic '5ks' case, compare the oscillatory ratio Du1/Du3
    (eq. Du1/Du3 = (D11*Omega + D13*Lambda) / (D13*Omega + D33*Lambda))
    with the non-oscillatory ratio Du1/Du3 = -Lambda/Omega.

    Returns 'k1+k2' when the oscillatory in-plane component dominates
    (|ratio_osc| >= 10 * |ratio_non_osc|), otherwise 'k1+k3'.

    Parameters
    ----------
    DD     : 3x3 bimaterial D matrix
    W      : 3x3 bimaterial W matrix
    Omega  : omega coupling parameter
    Lambda : lambda coupling parameter
    """
    D11 = DD[0, 0]
    D13 = DD[0, 2]
    D33 = DD[2, 2]

    ratio_osc_num = D11 * Omega + D13 * Lambda
    ratio_osc_den = D13 * Omega + D33 * Lambda

    if abs(ratio_osc_den) < 1e-30:
        # Denominator vanishingly small -> in-plane dominates
        return 'k1+k2'

    ratio_osc = ratio_osc_num / ratio_osc_den

    if abs(Lambda) < 1e-30 or abs(Omega) < 1e-30:
        # Non-oscillatory ratio undefined -- fall back to oscillatory sign
        ratio_non = 0.0
    else:
        ratio_non = -Lambda / Omega

    print '*** 5ks monoclinic case detected ***'
    print '    ratio_osc  (Du1/Du3 oscillatory)     = %.6e' % abs(ratio_osc)
    print '    ratio_non  (Du1/Du3 non-oscillatory) = %.6e' % abs(ratio_non)

    if abs(ratio_non) < 1e-30 or abs(ratio_osc) >= 10.0 * abs(ratio_non):
        print '    Decision: in-plane dominates  --> K_osc = K1 + i*K2'
        return 'k1+k2'
    else:
        print '    Decision: out-of-plane dominates --> K_osc = K1 + i*K3'
        return 'k1+k3'


mixity = classify_mode_mixity(d_star_n)

if mixity == '5ks':
    # resolve the ambiguity using the displacement-ratio test
    mixity = resolve_5ks(DD, W, Omega, Lambda)

if mixity == 'k1+k3':
    K = K1 + K3 * 1j
    K_no = Kii
elif mixity == 'k2+k3':
    K = K2 + K3 * 1j
    K_no = Ki
elif mixity == 'k1+k2':
    K = K1 + K2 * 1j
    K_no = Kiii


d2=K/(np.sqrt(2*np.pi)*(1+2*eps*1j)*np.cosh(np.pi*eps))
ds= 2*K_no/(np.sqrt(2*np.pi))

d=d_vector(Sw, delta[0])*d2
d_bar=d_vector(Sw, delta[1])*np.conjugate(d2)
d_star=dstar_vector(Sw, delta[2])*ds

def uk_field_c(k, r, theta):

    epsh=eps; deltah=delta; dh=d; d_barh=d_bar; d_starh=d_star
    if k==1:
      A=A1; p=p1; B_inv=B1_inv
    if k==2:
      A=A2; p=p2; B_inv=B2_inv

    def z_star(r, theta, p, deltah):
        zeta = np.array([
        [(np.cos(theta) + p[0] * np.sin(theta)) ** (deltah + 1), 0, 0],
        [0, (np.cos(theta) + p[1] * np.sin(theta)) ** (deltah + 1), 0],
        [0, 0, (np.cos(theta) + p[2] * np.sin(theta)) ** (deltah + 1)]])

        zstar = r ** (deltah + 1) * zeta
        return zstar

    z_d1= z_star(r, theta, p, deltah[0])
    z_d2= z_star(r, theta, p, deltah[1])
    z_d3= z_star(r, theta, p, deltah[2])

    osc1 = (math.e ** ((-1) ** (k + 1) * np.pi * epsh) * np.dot(np.dot(A, z_d1), np.dot(B_inv, dh))).real
    osc2 = (math.e ** ((-1) ** (k) * np.pi * epsh) * np.dot(np.dot(A, z_d2), np.dot(B_inv, d_barh))).real
    reg = np.dot(np.dot(A, z_d3), np.dot(B_inv, d_starh)).real

    # If any of the inputs are symbolic, the result might still have symbolic terms
    uk = osc1 + osc2 + reg

    return uk





from math import sqrt, atan2    

dz = B/Bnum
z_max = B
z_list = [round(i * dz, 6) for i in range(int(z_max / dz) + 1)]

def is_corner_z(z, z_list, tol=1e-6):
    return any(abs(z - target_z) < tol for target_z in z_list)

    
def export_displacements_to_inp_UN(model_name, part_name, set_name, step_name='Step-1', output_file='displacement_output_UN.txt'):
    from math import sqrt, atan2
    a = mdb.models[model_name].rootAssembly
    nodes_set = a.sets[set_name]
    nodes = nodes_set.nodes
    

    instance_name = 'Part-1-1'  # Assuming all nodes are from one instance

    with open(output_file, "w") as f:
        for node in nodes:
            #if node.label in corner_node_labels:
            x, y, z = node.coordinates
            r = sqrt(x**2 + y**2)
            theta = atan2(y, x)
            material = 1  # Assuming upper nodes belong to material 1
            if is_corner_z(z, z_list):
                displacement = uk_field_c(material, r, theta)
                displacement = [0.0 if abs(d) < 1e-15 else d for d in displacement]

                f.write("** Name: BC-Node-{} Type: Displacement/Rotation\n".format(node.label))
                f.write("*Boundary\n")

                node_id = "{}.{}".format(instance_name, node.label)  # <--- this is key

                if displacement[0] is not None:
                    f.write("{}, 1, 1, {:.10e}\n".format(node_id, displacement[0]))
                else:
                    f.write("{}, 1, 1\n".format(node_id))

                if displacement[1] is not None:
                    f.write("{}, 2, 2, {:.10e}\n".format(node_id, displacement[1])) #displacement[1]))
                else:
                    f.write("{}, 2, 2\n".format(node_id))

                if displacement[2] is not None:
                    f.write("{}, 3, 3, {:.10e}\n".format(node_id, displacement[2])) #displacement[2]))
                else:
                    f.write("{}, 3, 3\n".format(node_id))

    print("Displacement boundary conditions exported to", output_file)


def export_displacements_to_inp_LN(model_name, part_name, set_name, step_name='Step-1', output_file='displacement_output_LN.txt'):
    from math import sqrt, atan2
    a = mdb.models[model_name].rootAssembly
    nodes_set = a.sets[set_name]
    nodes = nodes_set.nodes

    instance_name = 'Part-1-1'  # Assuming all nodes are from one instance

    with open(output_file, "w") as f:
        for node in nodes:
            #if node.label in corner_node_labels:
            x, y, z = node.coordinates
            r = sqrt(x**2 + y**2)
            theta = -np.pi
            material = 2  # Assuming upper nodes belong to material 1
            if is_corner_z(z, z_list):
                displacement = uk_field_c(material, r, theta)
                displacement = [0.0 if abs(d) < 1e-15 else d for d in displacement]

                f.write("** Name: BC-Node-{} Type: Displacement/Rotation\n".format(node.label))
                f.write("*Boundary\n")

                node_id = "{}.{}".format(instance_name, node.label)  # <--- this is key

                if displacement[0] is not None:
                    f.write("{}, 1, 1, {:.10e}\n".format(node_id, displacement[0]))
                else:
                    f.write("{}, 1, 1\n".format(node_id))

                if displacement[1] is not None:
                    f.write("{}, 2, 2, {:.10e}\n".format(node_id, displacement[1]))
                else:
                    f.write("{}, 2, 2\n".format(node_id))

                if displacement[2] is not None:
                    f.write("{}, 3, 3, {:.10e}\n".format(node_id, displacement[2]))
                else:
                    f.write("{}, 3, 3\n".format(node_id))

    print("Displacement boundary conditions exported to", output_file)


def export_displacements_to_inp(model_name, part_name, step_name='Step-1', output_file='displacement_output.txt'):
    from math import sqrt, atan2

    a = mdb.models[model_name].rootAssembly
    nodes = a.instances[part_name].nodes

    instance_name = 'Part-1-1'  # Assuming all nodes are from one instance

    def crack_plane_nodes(x, y, z):
        return not ((x <= 0) and (y == 0))

    with open(output_file, "w") as f:
        for node in nodes:
            #if node.label in corner_node_labels:
            x, y, z = node.coordinates
            r = sqrt(x**2 + y**2)
            theta = atan2(y, x)
            material = 1 if y > 0 else 2
            rs=W-ac
            if crack_plane_nodes(x, y, z) and is_corner_z(z, z_list) and (np.any(x == -ac) or np.any(x == (-rs)) or y==h or y==-h or z==0 or z==B):
                displacement = uk_field_c(material, r, theta)
                displacement = [0.0 if abs(d) < 1e-15 else d for d in displacement]

                f.write("** Name: BC-Node-{} Type: Displacement/Rotation\n".format(node.label))
                f.write("*Boundary\n")

                node_id = "{}.{}".format(instance_name, node.label)  # Add instance name to node label

                if displacement[0] is not None:
                    f.write("{}, 1, 1, {:.10e}\n".format(node_id, displacement[0]))
                else:
                    f.write("{}, 1, 1\n".format(node_id))

                if displacement[1] is not None:
                    f.write("{}, 2, 2, {:.10e}\n".format(node_id, displacement[1]))
                else:
                    f.write("{}, 2, 2\n".format(node_id))

                if displacement[2] is not None:
                    f.write("{}, 3, 3, {:.10e}\n".format(node_id, displacement[2]))
                else:
                    f.write("{}, 3, 3\n".format(node_id))


    print("Displacement boundary conditions exported to", output_file)


export_displacements_to_inp('Model-1', 'Part-1-1', 'Step-1',)


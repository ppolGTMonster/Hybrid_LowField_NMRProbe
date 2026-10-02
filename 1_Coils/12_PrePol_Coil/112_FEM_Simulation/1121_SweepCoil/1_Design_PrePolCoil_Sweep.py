import math
import femm
import numpy as np
import matplotlib.pyplot as plt
import os
import shutil


# Coil Parameters
def exportB(FOVsize):
    temp_help = (FOVsize*2)

    dy = np.linspace(-temp_help,temp_help,20)
    dx = 0
    B = []

    for ty in dy:
        A=femm.mo_getpointvalues(dx,ty)
        B1 = A[1]
        B2 = A[2]
        Btemp=np.sqrt(B1*B1+B2*B2)
        B.append(Btemp)

    B = np.array(B)

    plt.figure(figsize=(10, 6))
    plt.plot(dy, B*1000, marker='o', linestyle='-', color='b')
    plt.title('2D Plot of B Field at center')
    plt.xlabel('dy (mm)')
    plt.ylabel('B (mT)')
    plt.grid()
    plt.axhline(0, color='black',linewidth=0.5, ls='--')
    plt.axvline(0, color='black',linewidth=0.5, ls='--')
    plt.axvline(x=FOVsize, color='blue', linewidth=1, linestyle='--',label='FOV')
    plt.axvline(x=-FOVsize, color='blue', linewidth=1, linestyle='--',label='FOV')
    plt.savefig('Bcenter.png')


class Coil:
    def __init__(self,c_len, r_windings_no, inset_no, inner_thin):
        # c_len:        Länge der gesamten Spule in mm
        # r_windings_no: Anzahl der Ebenen in der Mitte
        # inset_no:     Anzahl der zusätzlichen Ebenen Außen auf der Innenseite (Verengung
        # inner_thin:   Dünner in der Mitte um L zu reduzierens
        self.FEM_Cur = 20
        self.Tight_Spacing = False
        self.inset_layers = inset_no # 2

        #self.sample_radius = (15.6+2)/2 # [mm] -> Alte Auslegung
        
        self.sample_radius = (23.2)/2 # [mm]  -> neue Auslegung



        self.containment_dist = 2 #[mm] amount of material for containing the fluid + rx coil
        self.coil_length = c_len # [mm]
        self.wire_cs = 0.8 # [mm^2] wire cross section # 0.8 mm^2 => 1mm diameter
        self.wire_dia = 2 * math.sqrt(self.wire_cs/math.pi) # [mm] wire diameter
        self.r_thickness = self.wire_dia
        self.z_thickness = self.wire_dia
        self.z_spacing = self.wire_dia + 0.1 # cable spacing in z
        self.r_spacing = (self.wire_dia + 0.1) # cable spacing in r
        if self.Tight_Spacing:
            self.r_spacing *= 0.87 # Tighter wrap possible if layers are shifted
        self.z_windings = int(self.coil_length / self.z_spacing)
        self.r_windings = r_windings_no
        self.r_windings += self.inset_layers
        self.inner_thin = inner_thin # for real windings because of winding order
        self.winding_middle = r_windings_no
        self.winding_inner = inset_no

# Add Coil Geometries
def drawRectFromMid(r, z, r_len, z_len, label):
    femm.mi_drawrectangle(r-r_len/2, z-z_len/2, r+r_len/2, z+z_len/2)
    femm.mi_addblocklabel(r, z)
    femm.mi_selectlabel(r, z)
    femm.mi_setblockprop(label, 0, 0, 'Coil')
    femm.mi_clearselected()
    
def drawCircleFromMid(r, z, radius, label):
    femm.mi_drawarc(r+radius, z, r-radius, z, 180, 1)
    femm.mi_drawarc(r-radius, z, r+radius, z, 180, 1)
    femm.mi_addblocklabel(r, z)
    femm.mi_selectlabel(r, z)
    femm.mi_setblockprop(label, 0, 0, 'Coil')
    femm.mi_clearselected()


def OneIter(c):
    #FEMM Model
    femm.openfemm()
    femm.newdocument(0) # 0 = magnetostatic
    femm.mi_probdef(0,'millimeters', 'axi', 1e-8) # freq, units, type, precision
    # Materials
    femm.mi_getmaterial('Air')
    femm.mi_getmaterial('Copper')
    femm.mi_addmaterial('Water', 0.9999936, 0.9999936)
    # Circuits
    femm.mi_addcircprop('Coil', c.FEM_Cur, 1) # Name, Current, 1=series
    # Draw Geometries
    # Add Sample Geometries
    femm.mi_drawarc(0, -c.sample_radius, 0, c.sample_radius, 180, 1) # r1,z1,r2,z2, angle, maxseg
    femm.mi_addblocklabel(c.sample_radius/2, 0)
    femm.mi_selectlabel(c.sample_radius/2, 0)
    femm.mi_setblockprop('Water')
    femm.mi_clearselected()
    # Draw grid of conductors

    topleft = (c.sample_radius + c.containment_dist + c.r_thickness/2 - c.inset_layers*c.r_spacing, 
            (c.z_windings-1)/2 * c.z_spacing) # 11
    r0m = (c.sample_radius + c.containment_dist + c.r_thickness/2 - c.inset_layers*c.r_spacing) + c.winding_inner*c.r_spacing
    r0i = (c.sample_radius + c.containment_dist + c.r_thickness/2 - c.inset_layers*c.r_spacing) + 0*c.r_spacing
    r0o = (c.sample_radius + c.containment_dist + c.r_thickness/2 - c.inset_layers*c.r_spacing) + (c.winding_inner+c.winding_middle)*c.r_spacing

    for z_index in range(c.z_windings):
        for r_index in range(c.winding_middle):
            r =  r0m + r_index * c.r_spacing
            r2 = r0o + r_index * c.r_spacing
            z =  ((c.z_windings-1)/2 * c.z_spacing) - z_index * c.z_spacing
            if math.sqrt(r**2 + z**2) >= c.sample_radius + c.containment_dist + c.r_thickness/2:
                drawCircleFromMid(r, z, c.wire_dia/2, 'Copper')
                if (c.inner_thin ==False):
                    drawCircleFromMid(r2, z, c.wire_dia/2, 'Copper')

        for r_index in range(c.winding_inner):
            r =  r0i + r_index * c.r_spacing
            r2 = r0o + r_index * c.r_spacing
            z =  ((c.z_windings-1)/2 * c.z_spacing) - z_index * c.z_spacing
            if math.sqrt(r**2 + z**2) >= c.sample_radius + c.containment_dist + c.r_thickness/2:
                drawCircleFromMid(r,  z, c.wire_dia/2, 'Copper')
                if (c.inner_thin ==True):
                    drawCircleFromMid(r2, z, c.wire_dia/2, 'Copper')
            
    # Add surrounding Label
    femm.mi_addblocklabel(c.sample_radius/2, c.sample_radius * 2)
    femm.mi_selectlabel(c.sample_radius/2, c.sample_radius * 2)
    femm.mi_setblockprop('Air')
    femm.mi_clearselected()
    # Add boundary
    femm.mi_makeABC()
    # Analyze
    femm.mi_zoomnatural()
    femm.mi_saveas("polarization_coil.fem")
    femm.mi_analyze()
    femm.mi_loadsolution()
    femm.mi_loadsolution()
    femm.mo_showdensityplot(1, 0, 100e-3, 0, 'bmag')
    femm.mo_savebitmap("2DPlot.bmp")
    
    exportB(c.sample_radius)
    # Get Circuit characteristics
    coilProperties = femm.mo_getcircuitproperties('Coil')
    coil_R = coilProperties[1] / c.FEM_Cur *1000 #mOhm
    coil_L = coilProperties[2] / c.FEM_Cur *1e6 #uH
    A=femm.mo_getpointvalues(0,0)
    B1 = A[1]
    B2 = A[2]
    Btemp=np.sqrt(B1*B1+B2*B2)*1000
    print(f'Calculated Values: \n   R = {coil_R:.1f} mOhm \n   L = {coil_L:.1f} uH \n   Bcen = {Btemp:.1f} mT')

    with open('Log.txt','w') as file:
        file.write(f'R: {coil_R} mOhm \n')
        file.write(f'L: {coil_L} uH \n')
        file.write(f'Bcenter: {Btemp} mT\n')
        file.write(f'---------\n')
        file.write(f'FEM_Cur: {c.FEM_Cur}\n')
        file.write(f'inset_layers {c.inset_layers}\n')
        file.write(f'sample_radius {c.sample_radius}\n')
        file.write(f'containment_dist {c.containment_dist}\n')
        file.write(f'coil_length {c.coil_length}\n')
        file.write(f'wire_cs {c.wire_cs}\n')
        file.write(f'wire_dia {c.wire_dia}\n')
        file.write(f'r_thickness {c.r_thickness}\n')
        file.write(f'z_thickness {c.z_thickness}\n')
        file.write(f'z_spacing {c.z_spacing}\n')
        file.write(f'r_spacing  {c.r_spacing}\n')
        file.write(f'z_windings {c.z_windings}\n')
        file.write(f'r_windings {c.r_windings}  \n')
        file.write(f'inner_thin {c.inner_thin}\n')

    foldername = f"{c.coil_length}mm_{c.r_windings}mid_{c.inset_layers}in_{c.inner_thin}"
    new_folder_path = os.path.join(os.getcwd(), foldername)
    os.makedirs(new_folder_path, exist_ok=True)

    # Define the origin folder and the files to move
    origin_folder = os.getcwd()  
    files_to_move = ["Bcenter.png", "Log.txt", "polarization_coil.ans","2DPlot.bmp", "polarization_coil.fem"]  # List of files to move

    # Move the files to the new folder
    for file_name in files_to_move:
        source_file = os.path.join(origin_folder, file_name)
        destination_file = os.path.join(new_folder_path, file_name)
        
        # Move the file if it exists
        if os.path.exists(source_file):
            shutil.move(source_file, destination_file)
            #print(f"Moved: {file_name} to {new_folder_path}")
        else:
            ''
            #print(f"File not found: {source_file}")

    return coil_R, coil_L, Btemp

sweep_Nmid = np.arange(2, 5, 1)  # Note: the stop value is exclusive
sweep_length = np.arange(14, 28, 2)  # Note: the stop value is exclusive

Result = []



for idn,n in enumerate(sweep_Nmid):
    print(f"- n Step : {idn+1} of {len(sweep_Nmid)}")
    for idl,l in enumerate(sweep_length):
        print(f"---- L Step : {idl+1} of {len(sweep_length)}")
        c = Coil(l,n,1,True)
        coil_R, coil_L, Btemp = OneIter(c)
        Result.append([n, l, coil_R, coil_L, Btemp])

        print("---- finished ----")

Result = np.array(Result)

np.savetxt('sweep_result.csv', Result, delimiter=',', fmt='%.5f', header='n,l,R,L,Bcen', comments='')
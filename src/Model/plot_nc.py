import matplotlib.pyplot as plt
import numpy as np
import netCDF4 as nc

import tkinter as tk
import ttkbootstrap as ttk

from tkinter import filedialog
from tkinter import font

diags_dir="/home/users/thomas.allen/Fortran/New_Atmos"

CMAPS=[ "jet", "plasma", "gist_heat", "seismic", "rainbow",
        "Spectral", "Spectral_r" ]


class Plot:
   def __init__(self):
      self.window = ttk.Window(themename = "cyborg")
      self.window.title("Atmos - diags viewer")
      self.window.geometry("640x480")
      self.loaded    = False
      self.min_label = None
      self.max_label = None
      self.res_label   = None



      self.defFont  = font.nametofont("TkDefaultFont")
      self.defFont2 = font.nametofont("TkIconFont")
      self.defFont.configure(family="Times",
                             size=20,
                             weight=font.BOLD)
      self.defFont2.configure(family="Times",
                             size=16,
                             weight=font.NORMAL)


      self.window.option_add("*TCombobox*Listbox*Font", "Times 16")

      self.file_button = ttk.Button(self.window, text = "Load File",
                                    command = self.get_nc_file)

      self.quit_button = ttk.Button(self.window, text = "Quit",
                                    command = self.quit)

      self.window.bind('<q>',lambda event: self.quit())
      self.file_button.pack(pady = (24,4))
      self.quit_button.pack(pady = 8)

      self.fld2plot = tk.StringVar()

   def quit(self):
      plt.close()
      exit()

   def get_nc_file(self):
      filepath = filedialog.askopenfilename(initialdir=diags_dir,
                 filetypes=[("NetCDF Files", "*.nc"), ("All Files", "*.*")],
                 multiple = False)

      if filepath == () or filepath == "" : return

      self.nc_file  = nc.Dataset(filepath,'r')

      if self.loaded :
         self.destroy_menus()

      dims = list(self.nc_file.dimensions)

      if dims[0] == "Lambda" :

# Lambda-Phi plot

         self.N_lambda = self.nc_file.dimensions['Lambda'].size
         self.N_phi    = self.nc_file.dimensions['Phi'].size

         res_str       = str(self.N_lambda)+" x "+ str(self.N_phi)

         self.lmda = np.zeros([ self.N_phi, self.N_lambda ])
         self.phi  = np.zeros([ self.N_phi, self.N_lambda ])
         for i in range(self.N_lambda):
            for j in range(self.N_phi):
               self.lmda[j,i] = i*360.0/self.N_lambda
               self.phi[j,i]  = (j+0.5)*180.0/self.N_phi - 90.0
      else:

# Phi-sigma plot

         self.N_lambda = self.nc_file.dimensions['Phi'].size
         self.N_phi    = self.nc_file.dimensions['Levels'].size

         res_str       = str(self.N_lambda)+" x "+ str(self.N_phi)
         self.sigma    = self.nc_file.variables["sigma"][:]

         self.lmda = np.zeros([ self.N_phi, self.N_lambda ])
         self.phi  = np.zeros([ self.N_phi, self.N_lambda ])
         for i in range(self.N_lambda):
            for j in range(self.N_phi):
               self.lmda[j,i] = i*180.0/self.N_lambda
               self.phi[j,i]  = 1.0 - self.sigma[j]


      self.num_vars = len(self.nc_file.variables)
      self.var_names =[]
      for var in self.nc_file.variables:
         if var != "sigma" : self.var_names.append(var)


      if self.loaded :
         self.option_box["values"] = self.var_names
      else:
         self.label = ttk.Label(self.window, text = "Variable", 
                                font = "Times 20 bold")
         self.label.pack(pady = (8,0))

         self.option    = tk.StringVar(value = "None")
         self.option_box = ttk.Combobox(self.window, 
                                        font = "Times 16 bold",
                                        textvariable = self.option)
         self.option_box["values"] = self.var_names
         self.option_box.pack(pady = 4)
         self.option_box.bind("<<ComboboxSelected>>", self.plot_data)

         self.cmap    = tk.StringVar(value = CMAPS[0])
         self.cmap_box= ttk.Combobox(self.window, 
                                     font = "Times 16 bold",
                                     textvariable = self.cmap)
         self.cmap_box["values"] = CMAPS
         self.cmap_box.pack(pady = 4)
         self.cmap_box.bind("<<ComboboxSelected>>", self.plot_data)

      if self.res_label is None :
         self.res_label = ttk.Label(self.window, text = res_str,
                                    font = "Times 16 bold")
         self.res_label.pack()
      else:
         self.res_label.config(text = res_str)
  
      self.loaded = True


   def destroy_menus(self):
      self.option.set("None")

   def plot_data(self,event):
      plt.clf()
      field = self.option.get()
      fld = self.nc_file.variables[field][:]

      plt.title(field)

      minval = np.min(fld)
      maxval = np.max(fld)

      min_str = f"Minimum : {minval:.3f}"
      max_str = f"Maximum : {maxval:.3f}"

      if self.min_label is None :
         self.min_label = ttk.Label(self.window, text = min_str,
                                    font = "Times 16 bold")
         self.max_label = ttk.Label(self.window, text = max_str,
                                    font = "Times 16 bold")
         self.min_label.pack(pady = (8,0))
         self.max_label.pack(pady=2)
      else:
         self.min_label.config(text = min_str)
         self.max_label.config(text = max_str)

      cols = self.cmap.get()
      cplot = plt.contourf(self.lmda, self.phi, fld, cmap=cols)
      plt.colorbar(orientation="horizontal", fraction=0.1)
      plt.contour(self.lmda, self.phi, fld, levels=cplot.levels, colors='black')
      plt.show()

plt_win = Plot()
plt_win.window.mainloop()

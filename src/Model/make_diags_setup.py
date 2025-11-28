import sys

field_opts = { "U" : "1", "V" : "2", "TEMP" : "3", "HEIGHT" : "4",
               "PRESSURE" : "5", "TRACER" : "6"}

out_units  = { "TIMESTEP" : "1", "MINUTE" : "2", "HOUR" : "3", "DAY" : "4" }

def output_options(comm):
   comm = line.split()
   if comm[0].upper() != "OUTPUT" :
      print("Expecting Output as first diagnostic command")
      exit()
   opt = comm[1].upper()
   if opt == "EVERY" or opt == "ON" :
      if opt == "ON" :
         print("NOT CODED YET")
      else:
         out_str = " 0 "
         out_str = out_str + str(comm[2]) + " "
         out_str = out_str + out_units[comm[3].upper()]
   else:
      print("Expecting ON or EVERY as the output option")
      exit()

   if comm[4].upper() == "AFTER" :
      out_str = out_str + " " + comm[5]
      out_str = out_str + " " + out_units[comm[6].upper()]
   else:
      if comm[4].upper() == "" :
         out_str = out_str + " 0 0"
      else:
         print("Unrecogised text in output settings")
         print("          ", comm[4])
   return out_str


def parse_diags(comm):
   if comm[0].upper() == "TRACER" :
      k = 2
      vlab = "TR-" + comm[1] + "_"
      v_id = int(comm[1]) + 100
      out_str = str(v_id) + " "
   else:
      out_str = field_opts[comm[0].upper()] + " "
      k = 1
      vlab = comm[0].upper()

   if comm[k].upper() != "ON" :
      print("Expecting ON as the next option in diagnostic definition")
      exit()
   level = comm[k+1].upper()
   if level == "LEVEL" or level == "SURFACE" :
      if level == "SURFACE" :
         out_str = out_str + " 0 " + vlab +"_s"
      else:
         value   = comm[k+2] + " "
         out_str = out_str + " "+ value + vlab + value
   else:
      print("Options for ON are either SURFACE or LEVEL")
      print("Setup file has :",comm[2])
      exit()

   return out_str

filename = sys.argv[1]

with open(filename, "r") as file:

   k = 0
   for l in file:
     line = l.strip()
     if k == 0 and len(line) > 0 :
        k = 1
        print(output_options(line.split()))
     else:
        if len(line) > 0 :
           print(parse_diags(line.split()) )

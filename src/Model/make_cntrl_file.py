import sys

advection_opts = {"CUBIC" : "cubic_interp", "LINEAR" : "linear_interp"}
fld_adv_opts   = {"VELOCITY" : "UADVECT", "TEMPERATURE" : "TADVECT", 
                  "PRESSURE" : "LADVECT", "TRACER" : "TRADVECT"}

time_ints      = { "1MINUTE" : "secs_per_min","1HOUR" : "secs_per_hr",
                   "2HOURS" : "2*secs_per_hr", "3HOURS" : "3*secs_per_hr",
                   "1DAY" : "secs_per_day"}

grid_opts      = { "FILE" : "read_grid_file", "UNIFORM" : "uniform_grid",
                   "EXPONENTIAL" : "exponential_grid",
                   "CONSTANT" : "uniform_grid",
                   "LOGARITHMIC" : "logarithmic_grid",
                   "LOG_LINEAR" : "log_linear_grid",
                   "QUADRATIC" : "quadratic_grid",
                   "QUAD_LINEAR" : "quad_linear_grid",
                   "EXP_QUAD" : "exp_quad_grid",
                   "EXP_QUAD_LINEAR" : "exp_quad_lin_grid" }

ref_t_opts     = { "FILE" : "T_ref_from_rfile",
                   "ISOTHERMAL" : "T_ref_isothermal",
                   "CONSTLAPSE" : "T_ref_lapse" }

phys_opts      = { "NONE" : "no_physics", "NEURALNET" : "nn_physics",
                   "HELDSUAREZ" : "hs_physics" }

orog_opts      = { "NONE" : "no_hill", "GAUSSIAN" : "gauss_hill",
                   "FILE" : "real_orog" }

init_opts      ={ "SOLID_BODY" : "solid_body", 
                  "BAROCLINIC_WAVE" : "baroclinic_wave",
                  "HELDSUAREZ" : "held_suarez_sim",
                  "MOUNTAIN_WAVE" : "mountain_wave",
                  "RESTART" : "restart_dump" }

def parse_line(comm):
   curr_comm = comm[0].upper()
   next_comm = comm[1].upper()

   match curr_comm :
      case "NUMBER":
         if next_comm == "POINTS" :
            var = comm[2].upper()
            if var == "PHI" :
               out_str = "N_PNTS_PHI " + comm[3]
            elif var == "LAMBDA" :
               out_str = "N_PNTS_LAMBDA " + comm[3]
            else:
               print("Unrecognised variable :",var)
         elif next_comm == "LEVELS" :
            out_str = "N_PNTS_SIGMA " + comm[2]
         elif next_comm == "TRACERS" :
            out_str = "N_TRACERS " + comm[2]
         else:
            print(next_comm, " is not a valid option")
            exit()

      case "ADVECT":
         adv_opt   = comm[2].upper()
         out_str = fld_adv_opts[next_comm] + " " + advection_opts[adv_opt]

      case "TIME" :
        if next_comm == "PERIOD" :
           out_str = "TIME_PERIOD " + time_ints[comm[2].upper()]
        else:
            print(next_comm, " is not a valid option for time")
            exit()

      case "STEPS" :
         if next_comm != "PER" and next_comm != "PERIOD" :
            print("Expecting per or period here :",next_comm)
            exit()
         if next_comm == "PER" :
            next_comm = comm[2].upper()
            if next_comm != "PERIOD" :
               print("Expecting period here :",next_comm)
               exit()
            val = comm[3].upper()
         else:
            val = comm[2].upper()
         out_str = "STEPS_PER_PERIOD " + val

      case "RUN" :
         if next_comm != "LENGTH" and next_comm != "PERIOD" :
            print("Expecting lenght or period here :",next_comm)
            exit()

         if next_comm == "PERIOD" :
            out_str = "RUN_PERIOD " + time_ints[comm[2].upper()]
         else:
            out_str = "RUN_LENGTH " + comm[2]

      case "LINEAR":
         if next_comm != "SOLVER" :
            print("Expecting solver here :",next_comm)
            exit()
         out_str = "LIN_SOLVER " + comm[2]

      case "PHYSICS" :
         if next_comm != "PERIOD" and next_comm != "FREQUENCY" :
            print("Expecting either period or frequency here :",next_comm)
            exit()
         if next_comm == "PERIOD" :
            out_str = "PHYSICS_PERIOD " + time_ints[comm[2].upper()]
         else:
            out_str = "PHYSICS_FREQ " + comm[2]

      case "USE" :
         match next_comm :
            case "AUTODIFF" :
               if comm[2].upper() == "TRUE" :
                  out_str = "DUAL type(dual)"
               else:
                  out_str = "DUAL real"
            case "PHYSICS" :
               out_str = "PHYSICS_OPT " + phys_opts[comm[2].upper()]
            case "OROGRAPHY" :
               out_str = "OROG_OPT " + orog_opts[comm[2].upper()]
            case _:
               print("In valid option :", next_comm)
               exit() 

      case "GRID" :
         out_str = "STRETCH_GRID_OPTION " +  grid_opts[next_comm]

      case "REFERENCE" :
         match next_comm :
            case "PROFILE" :
               out_str = "T_REF_OPT " + ref_t_opts[comm[2].upper()]
            case "TEMPERATURE" :
               out_str = "T_REF_SURF " + comm[2]
            case "LAPSERATE" :
               out_str = "T_LAPSE_RATE " + comm[2]

      case "INITIAL" :
         out_str = "INITIAL_COND " +  init_opts[next_comm]
      
      case _:
         print("Unrecognised option")
         exit()

   return out_str


filename = sys.argv[1]

with open(filename, "r") as file:
   for l in file:
     line = l.strip()
     if len(line) > 0 : 
        print("#define ",parse_line(line.split()) )

run_type particle               # particle-resolved run
output_prefix out/pop_init            # prefix of output files
n_repeat 1                      # number of Monte Carlo repeats
n_part 100000                       # total number of particles
restart no                      # whether to restart from saved state (yes/no)
do_select_weighting yes         # whether to select weighting explicitly (yes/no)
weight_type power               # type of weighting
weighting_exponent -1           # exponent of the power weighting
t_max 0                        # total simulation time (s)
del_t 1                        # timestep (s)
t_output 1                     # output interval (0 disables) (s)
t_progress 0                    # progress printing interval (0 disables) (s)

do_camp_chem no                 # whether to use CAMP for chemistry
do_tchem no                     # whether to use TChem for chemistry

gas_data gas_data.dat           # file containing gas data
gas_init gas_init.dat           # initial gas concentrations

aerosol_data aero_data.dat      # file containing aerosol data
do_fractal no                   # whether to do fractal treatment
aerosol_init aero_init_pop_dist.dat                 # aerosol initial condition file

temp_profile temp.dat           # temperature profile file
pressure_profile pres.dat       # pressure profile file
height_profile height.dat       # height profile file
gas_emissions gas_emit.dat      # gas emissions file
gas_background gas_back.dat     # background gas concentrations file
aero_emissions aero_emit.dat    # aerosol emissions file
aero_background aero_back_none.dat              # aerosol background file
loss_function none              # loss function specification

rel_humidity 0.5                # initial relative humidity (1)
latitude 0                      # latitude (degrees, -90 to 90)
longitude 0                     # longitude (degrees, -180 to 180)
altitude 0                      # altitude (m)
start_time 0                    # start time (s since 00:00 UTC)
start_day 1                     # start day of year (UTC)

do_coagulation no               # whether to do coagulation (yes/no)
do_condensation no              # whether to do condensation (yes/no)
do_mosaic no                    # whether to do MOSAIC (yes/no)
do_nucleation no                # whether to do nucleation (yes/no)
do_immersion_freezing no        # whether to do freezing (yes/no)

rand_init 12                    # random initialization (0 to use time)
allow_doubling yes              # whether to allow doubling (yes/no)
allow_halving yes               # whether to allow halving (yes/no)
record_removals no              # whether to record particle removals (yes/no)
do_parallel no                  # whether to run in parallel (yes/no)

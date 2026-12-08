# Import the relevant modules for reading RAMSES outputs and visualising them
import yt
import numpy as np
from matplotlib import pyplot as plt
yt.set_log_level(0)
import os

# Load RAMSES snapshot with Yt
name = 'Thermal_CR_losses_run/'
snap=51 # Snapshot number to look at
snapstr = "%05d" % snap
path='/home/mferna08/projet_numerique/SN-CR_Feedback_for_Ramses/' + name
path_to_save_plots='/home/mferna08/projet_numerique/SN-CR_Feedback_for_Ramses/plots/plots_' + name
plot_titles = {'Thermal_run/': 'Thermal Feedback', 'Thermal_CR_run/': 'Thermal + CR Feedback', 'Thermal_CR_losses_run/': 'Thermal + CR Feedback + CR losses'}
ds = yt.load(path+'output_'+snapstr+'/info_'+snapstr+'.txt')

# Show projection maps
ad=ds.all_data()

# Total mass and current time:
m_tot = np.sum(ad['density']*ad['dx']**3)
print("The total gas mass is ",m_tot.in_units('Msun'))
time_Myr = ds.current_time.in_units('Myr')

#Density projection plot:
p = yt.ProjectionPlot(ds,'z', 'density',width=(15,'kpc'), method="max")
p.set_unit('density', 'g/cm**3')
p.set_figure_size(5)
p.set_zlim(('gas', 'density'), 1e-29, 1e-23)
p.annotate_title(plot_titles[name])
p.save(path_to_save_plots+'/Density_face_on.png')

# Star formation history
plt.ion() # So as to show plots
masses = ad['star', 'particle_mass'].in_units('Msun')
formation_time = ad['star', 'particle_birth_time'].in_units('yr')
time_yr = ds.current_time.in_units('yr')
time_range = [-100, time_yr.v] # years
n_bins = 100
hist, bins = np.histogram(formation_time, bins=n_bins, range=time_range,)
inds = np.digitize(formation_time, bins=bins)
time = (bins[:-1] + bins[1:])/2
sfr = np.array([masses[inds == j+1].sum()/(bins[j+1]-bins[j])
                for j in range(len(time))])

# SFR plot
fig1 = plt.figure()
plt.plot(time/1e6, sfr)
plt.title('Star formation rate for '  + plot_titles[name])
plt.xlabel('Time  [Myr]')
plt.ylabel(r'SFR  [M$_\odot$ yr$^{-1}$]')
plt.ylim(0, 0.0035)
fig1.savefig(os.path.join(path_to_save_plots, 'SFR.png'))

#CR plots:
if plot_titles[name] == 'Thermal + CR Feedback' or plot_titles[name] == 'Thermal + CR Feedback + CR losses':
    print([f for f in ds.field_list if f[0] == 'ramses'])
    f_th=('ramses', 'Pressure')
    f_cr=('ramses', 'hydro_non_thermal_pressure_01')
    ad = ds.all_data()
    P_th = ad[f_th]
    P_cr = ad[f_cr]
    print("Thermal pressure units:", P_th.units) 
    print("Cosmic ray pressure units:", P_cr.units)
    gamma, gamma_cr = 5/3, 4/3

    def e_th(field, data):
        return data['ramses', 'Pressure'] / (gamma - 1)

    def e_cr(field, data):
        return data.ds.arr(data['ramses', 'hydro_non_thermal_pressure_01'].v, 'code_pressure') / (gamma_cr - 1)

    def cr_ratio(field, data):
        return data.ds.arr(data['ramses','hydro_non_thermal_pressure_01'].v, 'code_pressure') / data['ramses','Pressure']
    
    ds.add_field(('gas', 'thermal_energy_density'), function=e_th,
             units='erg/cm**3', sampling_type='cell', force_override=True)
    ds.add_field(('gas', 'cosmic_ray_energy_density'), function=e_cr,
                units='erg/cm**3', sampling_type='cell', force_override=True)
    ds.add_field(('gas','cr_ratio'), function=cr_ratio, units='', sampling_type='cell', force_override=True)

    p = yt.ProjectionPlot(ds, 'z', ('gas', 'cosmic_ray_energy_density'),
                        weight_field=('gas', 'density'), width=(20, 'kpc'))
    p.set_zlim(('gas', 'cosmic_ray_energy_density'), 1e-27, 1e-11)
    p.annotate_title(plot_titles[name])
    p.save(path_to_save_plots + 'CR_energy_face_on.png')

    p = yt.ProjectionPlot(ds, 'x', ('gas', 'cosmic_ray_energy_density'),
                        weight_field=('gas', 'density'), width=(20, 'kpc'))
    p.set_zlim(('gas', 'cosmic_ray_energy_density'), 1e-27, 1e-11)
    p.annotate_title(plot_titles[name])
    p.save(path_to_save_plots + 'CR_energy_edge_on.png')

    p = yt.SlicePlot(ds, 'x', ('gas','cr_ratio'), width=(20,'kpc'))
    p.set_zlim(('gas', 'cr_ratio'), 1e-14, 1e4)
    p.annotate_title(plot_titles[name])
    p.set_cmap(('gas','cr_ratio'), 'RdBu_r')   
    p.save(path_to_save_plots + 'ratio_CR-thermal_edge_on.png')


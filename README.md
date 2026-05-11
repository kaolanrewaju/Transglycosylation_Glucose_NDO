# README.md
## `psindo_substratee_sim`
===============================================
`psindo_substratee_sim` is a MATLAB script that simulates glucose transport through the stomach and proximal small intestine together with enzymatic conversion of glucose to NDO. 
The model represents the stomach as a single compartment and the proximal small intestine as 458 serial compartments, allowing substrate movement, absorption, and reaction to be followed over time. 
All model states are expressed as amounts in mmol and include stomach glucose, glucose in each intestinal segment, and NDO in each intestinal segment.
In the current implementation, the simulation begins with a 50 mmol glucose bolus in the stomach and runs for 600 minutes. Stomach emptying is modeled as a first-order process, while transport through 
the proximal small intestine is represented as segment-to-segment advection. Glucose is absorbed from the intestinal compartments with first-order kinetics, and enzymatic glucose processing in each segment 
is described using Michaelis–Menten kinetics. A fixed fraction of the consumed glucose, defined by the parameter `phi`, is converted into NDO. The system is solved numerically in MATLAB using the stiff ODE 
solver `ode15s`, with nonnegativity constraints and tight tolerances to improve numerical stability. The script produces time-course plots for stomach glucose, total proximal small-intestinal glucose, total 
proximal small-intestinal NDO, and representative segment profiles for both glucose and NDO. It also assembles the final figures into a single-page poster-style PDF saved in the `Poster_Figures` directory.
To run the model, save the file as `psindo_substratee_sim.m`, open MATLAB in the project directory, and execute the script by typing `psindo_substratee_sim` in the Command Window.
If this code is used in academic work, it should be cited as software or project code. A suggested citation is: *Adeboye, A., & Olanrewaju, K. (2026). psindo_substratee_sim: MATLAB model of stomach and proximal small intestine glucose-to-NDO dynamics.*
The present version assumes no stomach absorption, no stomach enzymatic conversion, no NDO absorption, and no ongoing substrate input after the initial stomach bolus.

## `psindo_lactoseE_sim`
============================================
This MATLAB script simulates lactose processing in a two-compartment gastrointestinal model consisting of a stomach reservoir and a proximal small intestine (PSI) represented as 458 continuously stirred 
tank reactor (CSTR) segments in series. All model states are tracked as amounts in mmol, not concentrations, with concentrations computed internally only where needed for enzyme kinetics.At the start of the 
simulation, a lactose bolus is placed in the stomach. The stomach acts as a peripheral compartment that empties into the small intestine with first-order kinetics. In the current configuration, there is no stomach 
absorption, no ongoing feed after the initial bolus, and no enzymatic conversion in the stomach. This means the stomach’s only role is to release lactose into the proximal intestine over time according to the 
specified gastric emptying timescale.The proximal small intestine is modeled as a chain of many small, equal-volume segments to approximate axial transport. Material moves through the PSI by advection, with each 
segment passing its contents to the next at a constant first-order rate derived from the overall intestinal transit time. Within each segment, lactose can be processed by β-galactosidase using Michaelis–Menten kinetics. 
The kinetic parameters are based on literature values noted in the script, with the enzyme level exposed as an adjustable parameter. A fixed fraction of the lactose consumed by the enzyme is assigned to 
galacto-oligosaccharide (GOS) formation, controlled by the parameter phi. In other words, enzymatic lactose loss in the PSI is partially redirected into GOS production. GOS is then transported downstream through the 
same segmented intestinal chain. In the default setup, GOS absorption is disabled, and lactose absorption is also set to zero, so the model isolates transport and enzymatic conversion effects. The system is solved 
with MATLAB’s ode15s stiff solver, which is appropriate because the model includes many coupled compartments and potentially sharp concentration fronts. Tight tolerances, nonnegativity constraints, and a small maximum 
step size are used to improve numerical stability and preserve physically meaningful solutions. After solving, the script extracts the stomach lactose trajectory, the lactose distribution across PSI segments, and 
the GOS distribution across PSI segments. It then computes aggregate quantities such as total lactose in the PSI and total GOS in the PSI for visualization. Several figures are generated automatically, including the 
stomach lactose time course, total PSI lactose, total PSI GOS, and representative segment-level profiles for both lactose and GOS. A built-in figure export section then collects the last up to five visible figures 
and arranges them into a single one-page poster-style PDF. To preserve plot titles, axis labels, ticks, and legends, the script copies the main axes from each source figure into a tiled layout on a landscape page. 
The final PDF is saved to a folder named Poster_Figures in the current working directory, making it convenient for presentations, posters, or quick reporting. The script also includes a helper function that identifies 
the “main” axes in each figure by choosing the axes with the largest on-screen area, excluding legends and colorbars. This is used during PDF assembly so that the exported poster page reflects the primary content of 
each figure rather than auxiliary graphics. At the end of the file, the right-hand side function defines the model equations explicitly. The stomach equation includes inflow, gastric emptying, and optional absorption. 
The PSI equations handle lactose and GOS transport between segments, optional absorption terms, and lactose conversion to GOS through enzyme kinetics. Concentration-dependent reaction rates are computed from segment 
amounts divided by segment volume, then converted back to amount-based rates for the ODE system.In practical terms, this code is useful for exploring how gastric emptying, intestinal transit, enzyme loading, substrate 
concentration, and the lactose-to-GOS conversion fraction affect the spatial and temporal evolution of lactose and GOS in the upper gastrointestinal tract. The parameter block at the top of the script is designed to 
make these physiological and kinetic assumptions easy to modify for sensitivity studies or alternative scenarios.

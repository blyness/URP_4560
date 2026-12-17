We created a bounding region along the Canadian Rockies within which we can identify the formation of Alberta Clippers (low pressure systems that form near Alberta). We'll be focusing on a region that extends 250 km east of the Canadian Rockies from the southern border of Alberta up through the Northwest Territories. This data contains the winter months (Nov-Apr) from 2000-2025, although we'll be focusing only on time periods within this 25 year range when clipper events are identified. We'll be using a subset of the "ERA5 hourly data on single levels from 1940 to present" dataset on the Copernicus Climate Data Store (https://cds.climate.copernicus.eu/). The bounds of this dataset are 40 N, 70 N, -130 E, -100 E.

Once we have a database of hourly timesteps, we identify clippers at the first timestep at which the MSLP threshold is met while at the previous timestep it is not met(consecutive timesteps likely represent the same clipper event). This threshold is met if the difference between the lowest pressure value within the interior of the bounding region and the lowest pressure value along the edges of the bounding region is greater than 0.75 mb, a clipper event is defined at that timestep. Then, we collect the minimum MSLP value across each clipper event’s propagation within our masking region and assigned that value to each clipper event. Next, we create an attribute table compiling the time, latitude, longitude, and minimum mean sea level pressure (MSLP) center of each identified clipper event. Notably, we filter out clippers with MSLP minimums greater than 1020 mb, as these are likely just anomalous highs instead of actual clippers.

From here, we split between the primary program and a python toolbox. This program will ultimately produce a histogram of minimum MSLP values per clipper, which the toolbox does not do. However, the toolbox will repeats our analysis from clipper identification through the MSLP filtering step. Then, it continues by creating buffers with a radius of 810 km around each central MSLP minimum to visualize the spatial distribution and overall extent of clippers at cyclogenesis (average diameter of a clipper is about 15 degrees, or 1620 km). Finally, it runs a buffer overlap density analysis to identify regions most impacted by clippers, given a certain spatial extent value. The toolbox is set up to run through ArcGIS Pro, given the following user inputs:

(1) folder of NetCDF files (included in GitHub)
(2) output Geodatabase name
(3) name of attribute table
(4) name of clipper point dataset
(5) the buffer radius (default = 810 km)
(6) the raster cell size (default = 25 km)
(7) the name of an optional CSV file output

If successfully completed, the tool will report back to the user the following:
number of detected clipper events
number of events above 1020 mb and/or with missing lat/lon values excluded in the analysis
final number of clipper events
buffer radius
attribute table name
name of points
name of buffers
name of overlapping polygons
name of density raster
raster cell size

AI Disclosure: Codex, an agent of ChatGPT, was utilized to implement this project in a timely manner while still containing the code requirements needed for URP 4560's final project. For example, the chat would be asked to create a histogram of minimum MSLP events, but with a purple color map showing a range of clipper frequencies, bin range (2 mb), and specific font sizes for the axis labels & title. If Codex's output generated an error, the error code was copied into Codex and it worked towards a solution (this is how I discovered the original analyzed clipper data didn't have latitude & longitude values stored, so I went back and reanalyzed the raw downloaded data, using Codex to format the previous code in a nicer way). If Codex implemented a change I didn't foresee, I would copy a previous version of the code and tell it to start from that instead of the new code it generated. None of the figures or maps displayed in my final poster were "generated" by AI; they were all screenshots of real images or produced from real code. 

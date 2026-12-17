
# ============================================================
# Clipper Climatology Analysis Toolbox
# ============================================================

import arcpy
import os
import glob
import numpy as np
import pandas as pd
import xarray as xr


class Toolbox(object):

    def __init__(self):
        self.label = "Clipper Climatology Analysis"
        self.alias = "clipper"
        self.tools = [ProcessClipperDataset]


class ProcessClipperDataset(object):

    def __init__(self):
        self.label = "Process Clipper Dataset"
        self.description = (
            "Detect Clipper events, filter anomalous pressure "
            "events, create event points and buffers, and "
            "generate a buffer overlap density raster."
        )
        self.canRunInBackground = False

    # --------------------------------------------------------
    # Tool Parameters
    # --------------------------------------------------------

    def getParameterInfo(self):

        # Input NetCDF folder
        netcdf_folder = arcpy.Parameter(
            displayName="Input NetCDF Folder",
            name="netcdf_folder",
            datatype="DEFolder",
            parameterType="Required",
            direction="Input"
        )

        # Output geodatabase
        output_gdb = arcpy.Parameter(
            displayName="Output Geodatabase",
            name="output_gdb",
            datatype="DEWorkspace",
            parameterType="Required",
            direction="Input"
        )

        output_gdb.filter.list = ["Local Database"]

        # Event table name
        table_name = arcpy.Parameter(
            displayName="Event Table Name",
            name="table_name",
            datatype="GPString",
            parameterType="Required",
            direction="Input"
        )

        table_name.value = "Clipper_Event_Table"

        # Event point feature class name
        point_name = arcpy.Parameter(
            displayName="Event Point Feature Class Name",
            name="point_name",
            datatype="GPString",
            parameterType="Required",
            direction="Input"
        )

        point_name.value = "Clipper_Event_Points"

        # Buffer radius parameter
        buffer_radius_km = arcpy.Parameter(
            displayName="Clipper Buffer Radius (Kilometers)",
            name="buffer_radius_km",
            datatype="GPDouble",
            parameterType="Required",
            direction="Input"
        )

        buffer_radius_km.value = 810

        buffer_radius_km.filter.type = "Range"
        buffer_radius_km.filter.list = [1, 20000]

        # Overlap density raster cell size
        cell_size_km = arcpy.Parameter(
            displayName="Overlap Density Cell Size (Kilometers)",
            name="cell_size_km",
            datatype="GPDouble",
            parameterType="Required",
            direction="Input"
        )

        cell_size_km.value = 25

        cell_size_km.filter.type = "Range"
        cell_size_km.filter.list = [1, 100]

        # Optional CSV output
        csv_output = arcpy.Parameter(
            displayName="Optional CSV Output",
            name="csv_output",
            datatype="DEFile",
            parameterType="Optional",
            direction="Output"
        )

        csv_output.filter.list = ["csv"]

        return [
            netcdf_folder,
            output_gdb,
            table_name,
            point_name,
            buffer_radius_km,
            cell_size_km,
            csv_output
        ]

    # --------------------------------------------------------
    # Run Tool
    # --------------------------------------------------------

    def execute(self, parameters, messages):

        clipper = None

        try:

            # Retrieve user parameters
            netcdf_folder = parameters[0].valueAsText
            output_gdb = parameters[1].valueAsText
            table_name = parameters[2].valueAsText
            point_name = parameters[3].valueAsText
            buffer_radius_km = float(
                parameters[4].valueAsText
            )
            cell_size_km = float(
                parameters[5].valueAsText
            )
            csv_output = parameters[6].valueAsText

            if buffer_radius_km <= 0:
                raise ValueError(
                    "Buffer radius must be greater than zero."
                )

            if cell_size_km <= 0:
                raise ValueError(
                    "Overlap density cell size must be greater than zero."
                )

            if not arcpy.Exists(output_gdb):
                raise ValueError(
                    "The selected output geodatabase does not exist."
                )

            if not os.path.isdir(netcdf_folder):
                raise ValueError(
                    "The selected NetCDF folder does not exist."
                )

            # ------------------------------------------------
            # 1: Load Processed NetCDF Files
            # ------------------------------------------------

            arcpy.AddMessage(
                "Searching for processed NetCDF files..."
            )

            files = sorted(
                glob.glob(
                    os.path.join(
                        netcdf_folder,
                        "coords_[0-9][0-9][0-9][0-9].nc"
                    )
                )
            )

            if not files:
                raise ValueError(
                    "No coords_YYYY.nc files were found "
                    "in the selected folder."
                )

            arcpy.AddMessage(
                f"Found {len(files)} NetCDF files."
            )

            # ------------------------------------------------
            # 2: Merge files into one xarray dataset
            # ------------------------------------------------

            arcpy.AddMessage(
                "Opening and merging NetCDF files..."
            )

            clipper = xr.open_mfdataset(
                files,
                combine="by_coords",
                drop_variables=["step"],
                parallel=False
            )

            required_variables = [
                "mslpcount",
                "nonadjmin",
                "nonadjmin_lat",
                "nonadjmin_lon"
            ]

            missing_variables = [
                variable
                for variable in required_variables
                if variable not in clipper.variables
            ]

            if missing_variables:
                raise ValueError(
                    "Missing required NetCDF variables: "
                    + ", ".join(missing_variables)
                )

            arcpy.AddMessage(
                "NetCDF dataset successfully opened."
            )

            # ------------------------------------------------
            # 3: Identify clipper events with MSLP threshold
            # ------------------------------------------------

            arcpy.AddMessage(
                "Identifying Clipper events..."
            )

            count = (
                clipper["mslpcount"]
                .fillna(False)
                .astype(bool)
            )

            starts = (
                count &
                ~count.shift(time=1, fill_value=False)
            ).compute()

            event_id = (
                starts.cumsum("time")
                .where(count)
                .compute()
            )

            start_indices = np.flatnonzero(
                starts.values
            )

            start_times = (
                clipper.time.values[start_indices]
            )

            start_event_ids = (
                event_id.values[start_indices].astype(int)
            )

            event_starts = pd.DataFrame({
                "event_id": start_event_ids,
                "timestep_index": start_indices,
                "start_time": start_times
            })

            arcpy.AddMessage(
                f"Identified {len(event_starts)} Clipper events."
            )

            # ------------------------------------------------
            # 4: Locate minimum MSLP per clipper event
            # ------------------------------------------------

            arcpy.AddMessage(
                "Calculating minimum MSLP locations..."
            )

            event_data = clipper[
                [
                    "nonadjmin",
                    "nonadjmin_lat",
                    "nonadjmin_lon"
                ]
            ].compute()

            df = pd.DataFrame({
                "time": clipper.time.values,
                "event_id": event_id.values,
                "min_mslp": event_data[
                    "nonadjmin"
                ].values,
                "min_lat": event_data[
                    "nonadjmin_lat"
                ].values,
                "min_lon": event_data[
                    "nonadjmin_lon"
                ].values
            })

            # Remove rows without event IDs or pressure values
            df = df.dropna(
                subset=["event_id", "min_mslp"]
            )

            df["event_id"] = (
                df["event_id"].astype(int)
            )

            # Find the actual minimum pressure timestep
            idx = (
                df.groupby("event_id")["min_mslp"]
                .idxmin()
            )

            event_locations = (
                df.loc[idx]
                .rename(columns={"time": "min_time"})
                [
                    [
                        "event_id",
                        "min_mslp",
                        "min_time",
                        "min_lat",
                        "min_lon"
                    ]
                ]
            )

            # Combine event start times and minimum locations
            final_events = event_starts.merge(
                event_locations,
                on="event_id",
                how="inner"
            )

            # ------------------------------------------------
            # 5: Filter out events above 1020 mb
            # ------------------------------------------------

            arcpy.AddMessage(
                "Filtering events by minimum MSLP..."
            )

            events_before_filter = len(final_events)

            # Retain events whose minimum pressure is
            # 1020 hPa or lower.
            final_events = final_events[
                final_events["min_mslp"] <= 1020
            ].copy()

            events_after_filter = len(final_events)

            events_removed = (
                events_before_filter - events_after_filter
            )

            arcpy.AddMessage(
                f"Events before MSLP filtering: "
                f"{events_before_filter}"
            )

            arcpy.AddMessage(
                f"Events excluded (minimum MSLP > 1020 hPa): "
                f"{events_removed}"
            )

            arcpy.AddMessage(
                f"Events retained: {events_after_filter}"
            )

            # Check that minimum locations have valid coordinates
            events_before_coordinate_filter = len(final_events)

            final_events = final_events.dropna(
                subset=["min_lat", "min_lon"]
            ).copy()

            invalid_coordinates = (
                events_before_coordinate_filter -
                len(final_events)
            )

            if invalid_coordinates > 0:
                arcpy.AddWarning(
                    f"Excluded {invalid_coordinates} events "
                    "with missing minimum-location coordinates."
                )

            final_events = final_events.sort_values(
                "event_id"
            )

            if final_events.empty:
                raise ValueError(
                    "No valid Clipper events remain after "
                    "MSLP and coordinate filtering."
                )

            arcpy.AddMessage(
                f"Final number of events: {len(final_events)}"
            )

            # ------------------------------------------------
            # 6: Create Attribute Table
            # ------------------------------------------------

            arcpy.AddMessage(
                "Creating Clipper event table..."
            )

            table_path = os.path.join(
                output_gdb,
                table_name
            )

            if arcpy.Exists(table_path):
                arcpy.management.Delete(table_path)

            arcpy.management.CreateTable(
                output_gdb,
                table_name
            )

            fields = [
                ("event_id", "LONG"),
                ("timestep", "LONG"),
                ("start_time", "DATE"),
                ("min_mslp", "DOUBLE"),
                ("min_time", "DATE"),
                ("min_lat", "DOUBLE"),
                ("min_lon", "DOUBLE")
            ]

            for field_name, field_type in fields:
                arcpy.management.AddField(
                    table_path,
                    field_name,
                    field_type
                )

            cursor_fields = [
                "event_id",
                "timestep",
                "start_time",
                "min_mslp",
                "min_time",
                "min_lat",
                "min_lon"
            ]

            with arcpy.da.InsertCursor(
                table_path,
                cursor_fields
            ) as cursor:

                for row in final_events.itertuples(
                    index=False
                ):

                    cursor.insertRow((
                        int(row.event_id),
                        int(row.timestep_index),
                        pd.Timestamp(
                            row.start_time
                        ).to_pydatetime(),
                        float(row.min_mslp),
                        pd.Timestamp(
                            row.min_time
                        ).to_pydatetime(),
                        float(row.min_lat),
                        float(row.min_lon)
                    ))

            arcpy.AddMessage(
                f"Created event table with "
                f"{len(final_events)} records."
            )

            # ------------------------------------------------
            # 7: Create Event Points
            # ------------------------------------------------

            arcpy.AddMessage(
                "Creating Clipper event points..."
            )

            point_path = os.path.join(
                output_gdb,
                point_name
            )

            if arcpy.Exists(point_path):
                arcpy.management.Delete(point_path)

            arcpy.management.XYTableToPoint(
                table_path,
                point_path,
                "min_lon",
                "min_lat",
                coordinate_system=arcpy.SpatialReference(4326)
            )

            arcpy.AddMessage(
                "Created event point feature class."
            )

            # ------------------------------------------------
            # 8: Form buffers around each point
            # ------------------------------------------------

            arcpy.AddMessage(
                "Creating Clipper event buffers..."
            )

            buffer_name = "Clipper_Event_Buffers"

            buffer_path = os.path.join(
                output_gdb,
                buffer_name
            )

            if arcpy.Exists(buffer_path):
                arcpy.management.Delete(buffer_path)

            arcpy.analysis.Buffer(
                in_features=point_path,
                out_feature_class=buffer_path,
                buffer_distance_or_field=(
                    f"{buffer_radius_km} Kilometers"
                ),
                dissolve_option="NONE",
                method="GEODESIC"
            )

            arcpy.AddMessage(
                f"Created individual buffers with "
                f"a radius of {buffer_radius_km} km."
            )

            # ------------------------------------------------
            # 9: Run buffer overlap density function
            # ------------------------------------------------

            arcpy.AddMessage(
                "Calculating Clipper buffer overlap density..."
            )

            overlap_polygon_name = (
                "Clipper_Overlap_Areas"
            )

            overlap_polygon_path = os.path.join(
                output_gdb,
                overlap_polygon_name
            )

            density_raster_name = (
                "Clipper_Overlap_Density"
            )

            density_raster_path = os.path.join(
                output_gdb,
                density_raster_name
            )

            # Delete previous outputs
            if arcpy.Exists(overlap_polygon_path):
                arcpy.management.Delete(
                    overlap_polygon_path
                )

            if arcpy.Exists(density_raster_path):
                arcpy.management.Delete(
                    density_raster_path
                )

            # Canada Atlas Lambert projection
            canada_lambert = arcpy.SpatialReference(3978)

            # Convert cell size from kilometers to meters
            cell_size_meters = cell_size_km * 1000

            # Count overlapping buffer polygons
            arcpy.AddMessage(
                "Counting overlapping buffer polygons..."
            )

            with arcpy.EnvManager(
                outputCoordinateSystem=canada_lambert
            ):

                arcpy.analysis.CountOverlappingFeatures(
                    in_features=buffer_path,
                    out_feature_class=overlap_polygon_path,
                    min_overlap_count=1
                )

            arcpy.AddMessage(
                "Calculated polygon overlap counts."
            )

            # Convert overlap polygons to an integer raster
            arcpy.AddMessage(
                "Converting overlap polygons to raster..."
            )

            with arcpy.EnvManager(
                outputCoordinateSystem=canada_lambert,
                cellSize=cell_size_meters
            ):

                arcpy.conversion.PolygonToRaster(
                    in_features=overlap_polygon_path,
                    value_field="COUNT_",
                    out_rasterdataset=density_raster_path,
                    cell_assignment="MAXIMUM_AREA",
                    priority_field="NONE",
                    cellsize=cell_size_meters
                )

            arcpy.AddMessage(
                "Created Clipper overlap density raster."
            )

            arcpy.AddMessage(
                f"Raster cell size: {cell_size_km} km"
            )

            arcpy.AddMessage(
                f"Overlap density raster: "
                f"{density_raster_path}"
            )

            # ------------------------------------------------
            # 10: Export CSV file (optional)
            # ------------------------------------------------

            if csv_output:

                arcpy.AddMessage(
                    "Exporting event table to CSV..."
                )

                final_events.to_csv(
                    csv_output,
                    index=False
                )

                arcpy.AddMessage(
                    f"CSV exported to: {csv_output}"
                )

            # ------------------------------------------------
            # 11: Final Report
            # ------------------------------------------------

            arcpy.AddMessage(
                "-----------------------------------"
            )

            arcpy.AddMessage(
                "Clipper ANALYSIS COMPLETE"
            )

            arcpy.AddMessage(
                f"Total events detected: "
                f"{len(event_starts)}"
            )

            arcpy.AddMessage(
                f"Events excluded by MSLP filter: "
                f"{events_removed}"
            )

            arcpy.AddMessage(
                f"Events excluded for missing coordinates: "
                f"{invalid_coordinates}"
            )

            arcpy.AddMessage(
                f"Final events retained: "
                f"{len(final_events)}"
            )

            arcpy.AddMessage(
                f"Buffer radius: {buffer_radius_km} km"
            )

            arcpy.AddMessage(
                f"Event table: {table_path}"
            )

            arcpy.AddMessage(
                f"Event points: {point_path}"
            )

            arcpy.AddMessage(
                f"Event buffers: {buffer_path}"
            )

            arcpy.AddMessage(
                f"Overlap polygons: {overlap_polygon_path}"
            )

            arcpy.AddMessage(
                f"Overlap density raster: "
                f"{density_raster_path}"
            )

            arcpy.AddMessage(
                f"Overlap raster cell size: "
                f"{cell_size_km} km"
            )

            arcpy.AddMessage(
                "-----------------------------------"
            )

        except Exception as e:

            arcpy.AddError(
                f"Clipper analysis failed: {str(e)}"
            )

            raise

        finally:

            if clipper is not None:
                clipper.close()
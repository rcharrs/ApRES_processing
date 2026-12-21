% INITIALIZATION

% list_dat: list of the .txt names (example: 35.txt)
% list_ice: travel time (ms) guess for the ice base, using wiggle plots
% list_bed: travel time (ms) guess of the bed, using wiggle plots
% list_tr: traces to remove from the data because of a bad quality of the
% data from one or several geophones (bad connection from the geophone and the cable)   

path = dir; % To modify with directory
list_dat = [36]; % Example
list_ice = [0.22]; % Example
list_bed = [0.75]; % Example
list_tr = {[]}; % Example

data_path = fullfile(path, 'DATA');
res_path = fullfile(path, 'RESULTS');
plot_path = fullfile(path, 'PLOT');

geo_xlsx = fullfile(path,'Geode_ice_base_seabed_calc.xlsx'); % Find an example of the excel in the Github repository.
% For information, header of the file is: File_number; ice-base (ms); seabed (ms); ice-base (ms); seabed (ms); Longitude; Latitude; x_UTM35S; y_UTM35S; ApRES ice thickness (m); Geode ice thickness (m); Geode water thickness (m); Bed elev from ice surf (m); Ice draft MSL (WV) (m); Ice draft MSL (IceSat-2) (m); Bed elev MSL (WV) (m); Bed elev MSL (IceSat-2) (m); Bed elev BM3.7 (m); Bed elevation from BM ANTGG (m); Speed from ApRES and time pick


ice_thickness_file = fullfile(path,"ice_thickness_ApRES_survey_rb_2025_50m.tif"); % Find an example of the ApRES-derived ice thickness raster in the Github repository.
dem_file     = fullfile(path,"DEM_WV_2025_rb_50m.tif"); % Find an example of the WorldView DEM in the Github repository.

for i = 1:length(list_dat)
    %str_wpt = sprintf('%04d', list_wpt(i));  % ensures 4 digits with leading zeros
    dat = num2str(list_dat(i));
    files = dir(fullfile(data_path, sprintf('%s.txt', dat)));
    Process_seismic_ApRES(geo_xlsx, ice_thickness_file, dem_file, data_path, res_path, plot_path, files, dat, list_bed(i), list_ice(i), list_tr{i});

    %OUTPUT per seismic file
    
    % Files:
    % A .xyz file containing the following: 'id, X, Y, Seabed (ms), Ice base (ms), Ice thickness - radar (m), Surface - DEM (m), Water column - seis (m), Water column - radar (m), Ice base (m), Seabed -seis (m), Seabed final (m)'
        % id: file name (example: 35 for file 35.txt);
        % X, Y: x and y coordinates in EPSG:3031;
        % Seabed (ms): Two-way travel time of the chosen seabed reflection form seismic data;
        % Ice base (ms): Two-way travel time of the chosen ice base reflection form seismic data;
        % Ice thickness - radar (m): Ice thickness derived from ApRES survey;
        % Surface - DEM (m): Surface elevation from a WorldView DEM;
        % Water column - seis (m): Water column height from ice base and seabed reflections detected by seismic data;
        % Water column - radar (m): Water column height from ice base reflection from ApRES data and seabed reflections from seismic data;
        % Ice base (m): Ice base elevation derived from ApRES data;
        % Seabed -seis (m): Seabed elevation derived from seismic data only;
        % Seabed final (m): Seabed elevation derived from ApRES ice thickness and seismic seabed reflections;

    % Plots:
    % Wiggle plot of the seismic travel time per trace (geophone); blue line shows the location of the ice base reflection, red line indicates the reflection of the seabed.
    
    disp(num2str(list_dat(i)));
    disp(list_bed(i));
    disp(list_ice(i));
end
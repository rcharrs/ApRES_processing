
%% ===================== PARAMETERS =====================
function Process_seismic_ApRES(geo_xlsx, ice_thk_file, dem_file, data_path, out_path, plot_path, files, dat, bed_guess, ice_guess, bad_traces)
%dat = '273';
%wpt = '0060';

%ice_thk_m = -527.54;
%bed_guess = 0.620;
%ice_guess = 0.130;

%x0 = 1515290.109;
%y0 = 1068661.067;

    % Initial guesses (seconds)
    
    
    %% ===================== RASTER INPUTS =====================
    
    [ice_thk, R_ice] = readgeoraster(ice_thk_file);
    [dem, R_dem]     = readgeoraster(dem_file);
    
    ice_thk = double(ice_thk);
    dem     = double(dem);
    
    % handle no-data if needed
    ice_thk(ice_thk == 0) = NaN;
    dem(dem < -1e5) = NaN;
    
    %% ===================== GEOLOCATION (YOU MUST PROVIDE) =====================
        
    T = readtable(geo_xlsx);
    
    % Build the filename to match
    targetFile = [dat '.dat'];
    
    % Find matching row
    idx_match = find(strcmp(T.("File_number"), targetFile), 1);
    
    if isempty(idx_match)
        error('File number not found in table.');
    end
    
    % Extract latitude and longitude
    lat = T.Latitude(idx_match);
    lon = T.Longitude(idx_match);
    
    disp(lat);
    disp(lon);
    
    % Convert to EPSG:3031
    % Define projections
    % Define coordinate systems
    crs_geog = geocrs(4326);   % WGS84 (lat/lon)
    crs_proj = projcrs(3031);  % Antarctic Polar Stereographic
    
    % Convert to EPSG:3031
    [x0, y0] = projfwd(crs_proj, lat, lon);
    
    disp(x0);
    disp(y0);
    
    out = correlation_traces_to_get_peak(plot_path, data_path, files, ice_guess, bed_guess, bad_traces);
    seabed_pick_ms = out.seabed;
    ice_base_pick_ms = out.ice_base;
    
    %% ===================== LOOP =====================
    
    %for k = 1:length(files)
        %% ===================== SAMPLE RASTERS =====================
        
    % Ice thickness from radar
    [xg_ice, yg_ice] = worldGrid(R_ice);
    ice_thk_m = interp2(xg_ice, yg_ice, ice_thk, x0, y0);
    
    if isnan(ice_thk_m)
        % fallback: nearest non-NaN value
        valid = ~isnan(ice_thk);
    
        x_valid = xg_ice(valid);
        y_valid = yg_ice(valid);
        z_valid = ice_thk(valid);
    
        d2 = (x_valid - x0).^2 + (y_valid - y0).^2;
    
        [~, idx] = min(d2);
    
        ice_thk_m = z_valid(idx);
    end
    
    %ice_thk_m = ice_thk_m*(-1);
    disp(ice_thk_m);
    
    [xg_dem, yg_dem] = worldGrid(R_dem);
    surf_elev_m = interp2(xg_dem, yg_dem, dem, x0, y0);
    disp(surf_elev_m);
    
    t_bed = seabed_pick_ms / 1000;   % s
    t_ice = ice_base_pick_ms / 1000; % s
    
    v_ice = 3800;   % m/s P-wave ice (typical range 3500–3900)
    v_water = 1430.64; % m/s seawater
    
    t_ice_radar = (ice_thk_m * 2) / v_ice;
    
    ice_thickness_seis = (t_ice * v_ice) / 2;
    water_thick_seis   = ((t_bed - t_ice) * v_water) / 2;
    water_thick_radar    = ((t_bed - t_ice_radar) * v_water) / 2;
    
    %% To elevation
    % Ice base elevation
    ice_base_elev = surf_elev_m - ice_thk_m;
    
    % Seafloor elevation from seismic
    seafloor_elev_seis = ice_base_elev - water_thick_seis;
    seafloor_elev_radar = ice_base_elev - water_thick_radar;

    %% ===================== HANDLE NaN BED GUESS =====================
    if (ischar(bed_guess) || isstring(bed_guess)) && strcmpi(string(bed_guess),'nan')
        seafloor_elev_seis = NaN;
        seafloor_elev_radar = NaN;
    elseif isnumeric(bed_guess) && isnan(bed_guess)
        seafloor_elev_seis = NaN;
        seafloor_elev_radar = NaN;
    end
    
    ice_base_elev_out  = ice_base_elev;
    bed_elev_out      = seafloor_elev_seis;
    
    fprintf('  Ice thickness (seis): %.2f m\n', ice_thickness_seis); % Ice thickness elevation form ice base guess using seismic measurements (often incorrect, the seismic velocity in the ice is incertain)
    fprintf('  Ice thickness (radar): %.2f m\n', ice_thk_m); % Ice thickness elevation from ApRES measurements
    fprintf('  Water column (seis): %.2f m\n', water_thick_seis); % Water column height computed using the travel time difference between the bed and the ice base from seismic measurments only.
    fprintf('  Water column (radar): %.2f m\n', water_thick_radar); % Water column height computed using the travel time difference between the bed and the expected location of the ice base derived from ApRES measurments.
    fprintf('  Ice Base elevation: %.2f m\n', ice_base_elev); % Ice base elevation from ApRES measurements
    fprintf('  Seafloor elevation (seis): %.2f m\n', seafloor_elev_seis); % Bed elevation computed independentely of ApRES data, only with seismic data.
    fprintf('  Seafloor elevation (radar + seis): %.2f m\n', seafloor_elev_radar); % Final bed elevation    
    %h = waitbar(0,'Writing xyz Bed file');
    output_filename = fullfile(out_path, 'xyz', sprintf('%s.xyz', dat));
    disp(output_filename)
    fid_out = fopen(output_filename, 'w');
    %fid_out = fopen([input_folder,'/',tokens{1},'_ApRES_ice_elevations.xyz'],'w');
    fprintf(fid_out,'id, X, Y, Seabed (ms), Ice base (ms), Ice thickness - radar (m), Surface - DEM (m), Water column - seis (m), Water column - radar (m), Ice base (m), Seabed -seis (m), Seabed final (m)\n');
    fprintf(fid_out, '%s, %7.2f, %7.2f, %5.2f, %5.2f, %5.2f, %5.2f, %5.2f, %5.2f, %5.2f, %5.2f, %5.2f\n',...
            dat, x0, y0, seabed_pick_ms, ice_base_pick_ms, ice_thk_m, surf_elev_m, water_thick_seis, water_thick_radar, ice_base_elev, seafloor_elev_seis, seafloor_elev_radar);
 
end
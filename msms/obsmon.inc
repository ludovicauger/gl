        if (( $ENV{SYNOP_OBS} == 1 || $ENV{BUOY_OBS} == 1 ))
                   task obsmon_stat_synop
                     edit ARGS synop
        endif
        if (( $ENV{AIRCRAFT_OBS} == 1 ))
                   task obsmon_stat_aircraft
                     edit ARGS aircraft
        endif
        if (( $ENV{AMV_OBS} == 1 ))
                   task obsmon_stat_amv
                     edit ARGS amv
        endif
        if (( $ENV{TEMP_OBS} == 1 ))
                   task obsmon_stat_temp
                     edit ARGS temp
        endif
        if (( $ENV{PILOT_OBS} == 1 ))
                   task obsmon_stat_pilot
                     edit ARGS pilot
        endif
        if (( $ENV{AMSUA_OBS} == 1 ))
                   task obsmon_stat_amsua
                     edit ARGS amsua
        endif
        if (( $ENV{AMSUB_OBS} == 1 ))
                   task obsmon_stat_amsub
                     edit ARGS amsub
        endif
	if (( $ENV{ATMS_OBS} == 1 ))
	           task obsmon_stat_atms
	             edit ARGS atms
        endif
        if (( $ENV{IASI_OBS} == 1 ))
                   task obsmon_stat_iasi
                     edit ARGS iasi
        endif
        if (( $ENV{PAOB_OBS} == 1 ))
                   task obsmon_stat_paob
                     edit ARGS paob
        endif
        if (( $ENV{SCATT_OBS} == 1 ))
                   task obsmon_stat_scatt
                     edit ARGS scatt
        endif
        if (( $ENV{GPSRO_OBS} == 1 ))
                   task obsmon_stat_limb
                     edit ARGS limb
        endif
        if (( $ENV{RADAR_OBS} == 1 ))
                   task obsmon_stat_radar
                     edit ARGS radar
        endif

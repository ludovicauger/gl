        if (( $ENV{SYNOP_OBS} == 1 || $ENV{BUOY_OBS} == 1 || $ENV{AIRCRAFT_OBS} == 1 || $ENV{TEMP_OBS} == 1 || $ENV{PILOT_OBS} == 1  || $ENV{AMV_OBS} == 1 ))
                   task makeodb2_conv
                     edit ARGS $ENV{ANAATMO} ECMA conv
        endif
        if (( $ENV{AMSUA_OBS} == 1 ))
                   task makeodb2_amsua
                     edit ARGS $ENV{ANAATMO} ECMA amsua
        endif
        if (( $ENV{AMSUB_OBS} == 1 ))
                   task makeodb2_amsub
                     edit ARGS $ENV{ANAATMO} ECMA amsub
        endif
        if (( $ENV{IASI_OBS} == 1 ))
                   task makeodb2_iasi
                     edit ARGS $ENV{ANAATMO} ECMA iasi
        endif
        if (( $ENV{PAOB_OBS} == 1 ))
                   task makeodb2_paob
                     edit ARGS $ENV{ANAATMO} ECMA paob
        endif
        if (( $ENV{SCATT_OBS} == 1 ))
                   task makeodb2_scatt
                     edit ARGS $ENV{ANAATMO} ECMA scatt
        endif
        if (( $ENV{GPSRO_OBS} == 1 ))
                   task makeodb2_limb
                     edit ARGS $ENV{ANAATMO} ECMA limb
        endif
        if (( $ENV{RADAR_OBS} == 1 ))
                   task makeodb2_radar
                     edit ARGS $ENV{ANAATMO} ECMA radar
        endif

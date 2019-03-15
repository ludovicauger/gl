                   if (( $ENV{SYNOP_OBS} == 1 || $ENV{BUOY_OBS} == 1 || $ENV{AIRCRAFT_OBS} == 1 || $ENV{MODESEHS_OBS} ==1 ||  $ENV{TEMP_OBS} == 1 || $ENV{PILOT_OBS} == 1  || $ENV{GNSS_OBS} ==1 || $ENV{SGNSS_OBS} ==1 ))
                     task Bator_conv
                      edit ARGS 1 1 VAR conv
                   endif
                   if (( $ENV{AMV_OBS} == 1))
                   task Bator_amv
                      edit ARGS 1 1 VAR amv
                   endif
                   if (( $ENV{AMSUA_OBS} == 1))
                   task Bator_amsua
                      edit ARGS 1 1 VAR amsua
                   endif
                   if (( $ENV{AMSUB_OBS} == 1))
                   task Bator_amsub
                      edit ARGS 1 1 VAR amsub
                   endif
                   if (( $ENV{IASI_OBS} == 1))
                   task Bator_iasi
                      edit ARGS 1 1 VAR iasi
                   endif
                   if (( $ENV{SEV_OBS} == 1))
                   task Bator_sev
                      edit ARGS 1 1 VAR sev
                   endif
                   if (( $ENV{SEVIRI_OBS} == 1))
                   task Bator_sevb
                      edit ARGS 1 1 VAR sevb
                   endif
                   if (( $ENV{SCATT_OBS} == 1))
                   task Bator_scatt
                      edit ARGS 1 1 VAR scatt
                   endif
                   if (( $ENV{ATMS_OBS} == 1))
                   task Bator_atms
                      edit ARGS 1 1 VAR atms
                   endif
                   if (( $ENV{CRIS_OBS} == 1))
                   task Bator_cris
                      edit ARGS 1 1 VAR cris
                   endif
                   if (( $ENV{HIRS_OBS} == 1))
                   task Bator_hirs
                      edit ARGS 1 1 VAR hirs
                   endif
                   if (( $ENV{PAOB_OBS} == 1))
                   task Bator_paob
                      edit ARGS 1 1 VAR paob
                   endif
                   if (( $ENV{RADAR_OBS} == 1))
                   task Bator_radar
                      edit ARGS 1 1 VAR radarv
                   endif
                   if (( $ENV{GPSRO_OBS} == 1))
                   task Bator_gpsro
                      edit ARGS 1 1 VAR gpsro
                   endif

!
! Template for FA 2 NETCDF translation
!
!TYPE nctrans
!        CHARACTER(LEN=clen) :: full_name =' ' ! Full FA name
!        CHARACTER(LEN=clen) :: ncname =' '    ! NETCDF name
!        CHARACTER(LEN=clen) :: unit =' '      ! Unit as given in NETCDF file
!        CHARACTER(LEN=clen) :: txt =' '       ! NETCDF text
!END TYPE nctrans
!

i=i+1 
nc_tab( i ) = nctrans('CLSMAXITEMPERAT','max2mT','Kelvin','Max 2m temperature')
i=i+1 
nc_tab( i ) = nctrans('CLSMINITEMPERAT','min2mT','Kelvin','Min 2m temperature')
i=i+1 
nc_tab( i ) = nctrans('CLSTEMPERATURE','tas','Kelvin','2m temperature')
i=i+1 
nc_tab( i ) = nctrans('MSLPRESSURE','mslp','hPa','Mean sea level pressure')
i=i+1 
nc_tab( i ) = nctrans('SURFPRESSION','ps','hPa','Surface pressure')

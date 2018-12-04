        subroutine print_geoinfo(modgeo)

        use mod_kons, only : jprb
        use mod_mpi, only : myproc
        use mod_luio, only : nout

        use typez

        implicit none

        type(geometry), intent(in) :: modgeo

        IF ( modgeo%center + modgeo%subcenter + modgeo%process /= -3 ) THEN
        write(nout(myproc),*)'Data comes from:',modgeo%center,modgeo%subcenter,modgeo%process
        write(nout(myproc),*)'Projection     :',modgeo%projection
        write(nout(myproc),*)'Nlon,Nlat,Nlev :',modgeo%nlon,modgeo%nlat,modgeo%nlev
        write(nout(myproc),*)'South,West     :',modgeo%south,modgeo%west
        write(nout(myproc),*)'North,East     :',modgeo%north,modgeo%east
        ENDIF

        IF ( modgeo%lonc < 998._jprb .AND. modgeo%latc < 998._jprb ) THEN
        write(nout(myproc),*)'Latc,Lonc      :',modgeo%latc,modgeo%lonc
        write(nout(myproc),*)'Dlon,Dlat      :',modgeo%dlon,modgeo%dlat 
        ENDIF

        SELECT CASE (modgeo%projection)

        CASE(0,10)
        write(nout(myproc),*)'Polon,Polat    :', &
        modgeo%polon,modgeo%polat

        CASE(3)
        write(nout(myproc),*)'Projlon,Projlat(1,2)    :', &
        modgeo%projlon,modgeo%projlat,modgeo%projlat2

        CASE(5)
        write(nout(myproc),*)'Projlon,Projlat    :', &
        modgeo%projlon,modgeo%projlat

        CASE(11)
        write(nout(myproc),*)'Lonc, Latc, Beta    :', &
        modgeo%lonc,modgeo%latc,modgeo%projlon

        END SELECT

        IF ( modgeo%nlon_e /=-1 .OR. &
        modgeo%nlat_e /=-1 .OR. &
        modgeo%nlon_i /=-1 .OR. &
        modgeo%nlat_i /=-1 .OR. &
        modgeo%truncx /=0  .OR. &
        modgeo%truncy /=0         ) THEN

          ! This is a FA file
          write(nout(myproc),*)'E - zone   (x,y) ',modgeo%nlon_e,modgeo%nlat_e
          write(nout(myproc),*)'I - zone   (x,y) ',modgeo%nlon_i,modgeo%nlat_i
          write(nout(myproc),*)'Truncation (x,y) ',modgeo%truncx,modgeo%truncy

          SELECT CASE(modgeo%cie)
          CASE (-1) ; write(nout(myproc),*)'Data is C+I+E gridpoint'
          CASE ( 0) ; write(nout(myproc),*)'Data is C+I   gridpoint'
          CASE ( 1) ; write(nout(myproc),*)'Data is C+I+E spectral/gridpoint'
          CASE DEFAULT
             write(nout(myproc),*)'Can not handle cie == ',modgeo%cie
             CALL abort

          END SELECT

        ENDIF

        IF ( modgeo%arakawa /= '#' ) write(nout(myproc),*)'Grid staggering is of type arakawa:',modgeo%arakawa

        call flush(nout(myproc))

        end subroutine print_geoinfo

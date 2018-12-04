      subroutine FAbyRadar(iret)

      use mod_kons, only : jprb, jpim 
      use mod_luio, only : nout
      use mod_radar, only : radaractive, rdnam  
      use mod_nml, only : nscans, lhydro
      use mod_mpi, only : myproc

      implicit none
   
      integer(kind=jpim), intent(out) :: iret

      real :: t1,t2

    !
    !! Executables !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
    !

        call cpu_time(t1)

        CALL PreProcessFields
       
        CALL RadarObOp

        CALL Overlap

        if ( ( sum(radaractive(1:nscans,1)) /= nscans .AND. sum(radaractive(1:nscans,2)) /= nscans ) .OR. &
             ( .not.lhydro                            .AND. sum(radaractive(1:nscans,2)) /= nscans ) ) then
        CALL cpu_time(t2)
        write(nout(myproc),*) 'FAbyRadar: proc=',myproc,&
        ' on radar '//trim(adjustl(rdnam))//' not enough overlap. SKIP THIS RADAR secs=',t2-t1
        iret=-1
        return
        endif

        if ( lhydro .AND. sum(radaractive(1:nscans,1)) == nscans ) then

        CALL DataVoidAreas('REF')

        CALL FldAlgnByLevel('REF')

        endif

        if ( sum(radaractive(1:nscans,2)) == nscans ) then

        CALL DataVoidAreas('WND')

        CALL FldAlgnByLevel('WND')

        endif

        CALL PostProcessFields

        iret=0
        CALL cpu_time(t2)
        write(nout(myproc),*) 'FAbyRadar: proc=',myproc,' on radar '//trim(adjustl(rdnam))//' FAbyRadar(secs) ',t2-t1

        end subroutine FAbyRadar

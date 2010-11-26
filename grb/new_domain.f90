SUBROUTINE new_domain(ounit,geo,file,afull,bfull,ahalf,bhalf,maxl)

 !
 ! Create new domain with geometry given in geo
 !

 USE glkind, ONLY: jpim,jprb
 USE griblist, ONLY : glist,geometry,gribkey,check_geo

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim),          INTENT(IN   ) :: ounit,maxl
 REAL(KIND=jprb),             INTENT(IN   ) :: afull(maxl),bfull(maxl),    &
                                    ahalf(maxl),bhalf(maxl)
 TYPE (geometry),  INTENT(INOUT) :: geo
 CHARACTER(LEN=*), INTENT(IN   ) :: file

 ! Local

 INTEGER(KIND=jpim) :: iret
 TYPE (gribkey)  :: key

 REAL(KIND=jprb), ALLOCATABLE :: fld(:,:)

 ! -----------------------------------------------------
 ! Set key

 key=gribkey(001,006,000,105,2004,11,17,00,00,00,0,0,0,0,0,16,   &
             0._jprb,0._jprb,0._jprb,0._jprb,'#',.TRUE.,.FALSE.)

 geo%center  = 82
 geo%process = 1

 ! Copy vertical levels

 IF (geo%nlev > 1 ) THEN

    IF (SUM(ahalf) > 0 ) THEN 
       ALLOCATE(glist%ahalf(geo%nlev+1)) 
       ALLOCATE(glist%bhalf(geo%nlev+1)) 
       glist%ahalf = ahalf(1:geo%nlev+1)
       glist%bhalf = bhalf(1:geo%nlev+1)
    ELSEIF (SUM(afull) > 0 ) THEN 
       ALLOCATE(glist%afull(geo%nlev))
       ALLOCATE(glist%bfull(geo%nlev)) 
       glist%afull = afull(1:geo%nlev)
       glist%bfull = bfull(1:geo%nlev)
    ELSE
       WRITE(6,*)'No levels specified'
       geo%nlev = 0
    ENDIF

 ENDIF

 CALL check_geo(geo)

 CALL PBOPEN(ounit,file,'W',iret)
 ALLOCATE(fld(geo%nlon,geo%nlat))
 fld = 1._jprb
 CALL gwrite(ounit,geo,key,fld)
 CALL pbclose(ounit,iret)

 RETURN

END SUBROUTINE new_domain

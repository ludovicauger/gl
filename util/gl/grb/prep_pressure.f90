SUBROUTINE prep_pressure(nreadkey,allfld)
 
 !
 ! Extract 3D pressure and store it for later usage
 ! 
 ! Ulf Andrae, SMHI, June 2016
 !

 USE glkind,           ONLY: jpim,jprb
 USE typez,            ONLY: gribkey
 USE konstants,        ONLY: ps,pfull,phalf,zz,zt,lprep_helpers, &
                             input_is_ecmwf
 USE griblist,         ONLY: glist,soft_check_key
 USE namelist_control, ONLY: readkey,outgeo

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local variables

 INTEGER(KIND=jpim) :: i
 REAL(KIND=jprb) :: t(outgeo%nlon,outgeo%nlat,outgeo%nlev)
 
 TYPE(gribkey) :: key

 LOGICAL :: do_z = .FALSE.
 
 !------------------------------------------------------------------------------
 !        
 ! Loop over all postprocessing variables.
 ! I.e. the ones that have been defined in the pppkey.
 ! Restore the old nreadkey for usage further down
 !
 ALLOCATE(ps(outgeo%nlon,outgeo%nlat))

 key%ppp = 001
 key%lll = 000
 key%ttt = 105
 key%tri = 0

 CALL soft_check_key(key,readkey,nreadkey)
 IF ( key%pos == -1 ) THEN
    key%ppp = 152
    key%lll = 001
    key%ttt = 109
    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos == -1 ) THEN
       WRITE(6,*)'Could not find PS'
       CALL abort
    ENDIF
    input_is_ecmwf = .TRUE.
 ENDIF

 ps(:,:) = allfld(:,:,key%pos)
 IF ( MAXVAL(ps) < 100._jprb ) ps = EXP(ps)


 ! Prepare pressure on model levels

 IF ( outgeo%nlev > 0 ) THEN
  IF ( .NOT. ALLOCATED(pfull) ) THEN

   ALLOCATE(pfull(outgeo%nlon,outgeo%nlat,outgeo%nlev))
   DO i=1,outgeo%nlev
    pfull(:,:,i) = glist%afull(i) + glist%bfull(i) * ps(:,:)
   ENDDO

  ENDIF
  IF ( .NOT. ALLOCATED(phalf) ) THEN

   ALLOCATE(phalf(outgeo%nlon,outgeo%nlat,outgeo%nlev+1))
   phalf(:,:,outgeo%nlev+1) = ps(:,:)
   DO i=1,outgeo%nlev
    phalf(:,:,i) = glist%ahalf(i) + glist%bhalf(i) * ps(:,:)
   ENDDO

  ENDIF

  IF ( .NOT. ALLOCATED(zz) ) THEN

   do_z = .TRUE.
   key%ppp = 011
   key%ttt = 109
   key%name = '#'

   DO i=1,outgeo%nlev

    key%lll = i

    CALL soft_check_key(key,readkey,nreadkey)
    IF ( key%pos ==-1 ) THEN
     do_z = .FALSE.
     EXIT
    ELSE
     t(:,:,i) = allfld(:,:,key%pos)
    ENDIF

   ENDDO

   IF ( do_z ) THEN

    ALLOCATE(zz(outgeo%nlon,outgeo%nlat,outgeo%nlev), &
             zt(outgeo%nlev,outgeo%nlon,outgeo%nlat))

    i = outgeo%nlev

    CALL thicky(outgeo%nlon,outgeo%nlat, &
         ps,t(:,:,i),   &
         pfull(:,:,i),t(:,:,i), &
         zz(:,:,i))

         zt(i,:,:) = zz(:,:,i)

    DO i = outgeo%nlev-1,1,-1

       CALL thicky(outgeo%nlon,outgeo%nlat, &
            pfull(:,:,i+1),t(:,:,i+1),    &
            pfull(:,:,i),t(:,:,i),zz(:,:,i))

       zt(i,:,:) = zz(:,:,i) + zt(i+1,:,:)
       zz(:,:,i) = zz(:,:,i) + zz(:,:,i+1) 
          
    ENDDO

   ENDIF

  ENDIF

 ENDIF

 lprep_helpers = .FALSE.

 RETURN

 END SUBROUTINE prep_pressure

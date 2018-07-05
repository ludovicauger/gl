SUBROUTINE makelfi(outfile,outgeo,  &
                   inature,isea,itown,iwater)

 !        
 ! Create a lfi file
 !
 ! Ulf Andrae, SMHI, 2011
 !

 USE glkind,     ONLY : jpim,jprb,jprd
 USE typez,      ONLY : geometry,gribkey
 USE lfi_header, ONLY : lfih,lfilog
 USE konstants,  ONLY : radi

 IMPLICIT NONE

 ! Input
 CHARACTER(LEN=*), INTENT(IN   ) :: outfile
 TYPE(geometry),   INTENT(INOUT) :: outgeo
 INTEGER(KIND=jpim) :: inature,isea,itown,iwater

 ! Local

 INTEGER(KIND=jpim) :: iret,irec,i,ilen,ilenc,j

 REAL(KIND=jprb ) :: delta,west,south,           &
                       wx,wxi,wy,wyi

 !-------------------------------------------------------------------------

 !
 ! Set lfi geometry variables
 !
 SELECT CASE(outgeo%projection) 

 CASE(-1)
   south = outgeo%south
   west  = outgeo%west
 CASE(3)

   CALL reglambert2(outgeo%west,outgeo%south,           &
     wx,wy,1,1,                                         &
     outgeo%projlon,                                    &
     outgeo%projlat,                                    &
     outgeo%projlat2,                                   &
     1)

   wxi = wx - outgeo%dlon
   wyi = wy - outgeo%dlat
      
   CALL reglambert2(west,south,                         &
     wxi,wyi,1,1,                                       &
     outgeo%projlon,                                    &
     outgeo%projlat,                                    &
     outgeo%projlat2,                                   &
     -1)

 CASE DEFAULT

 END SELECT


 CALL get_lfih_ind('RPK',i)
 lfih%conf(i)%val = TRANSFER(REAL(SIN(outgeo%projlat*radi),JPRD),1_jprd)
 CALL get_lfih_ind('LATORI',i)
 lfih%conf(i)%val = TRANSFER(REAL(south,JPRD),1_jprd)
 CALL get_lfih_ind('LONORI',i)
 lfih%conf(i)%val = TRANSFER(REAL(west,JPRD),1_jprd)
 CALL get_lfih_ind('LAT0',i)
 lfih%conf(i)%val = TRANSFER(REAL(outgeo%projlat,JPRD),1_jprd)
 CALL get_lfih_ind('LON0',i)
 lfih%conf(i)%val = TRANSFER(REAL(outgeo%projlon,JPRD),1_jprd)

 CALL get_lfih_ind('XHAT',i)
 DEALLOCATE(lfih%conf(i)%val)
 ALLOCATE(lfih%conf(i)%val(outgeo%nlon+2))
 delta = -outgeo%dlon/2._jprb
 lfih%conf(i)%val(1) = TRANSFER(REAL(delta,JPRD),1_JPRD)
 DO j=1,outgeo%nlon+1
    delta = delta + outgeo%dlon
    lfih%conf(i)%val(j+1) = TRANSFER(REAL(delta,JPRD),1_JPRD)
 ENDDO
 
 CALL get_lfih_ind('YHAT',i)
 DEALLOCATE(lfih%conf(i)%val)
 ALLOCATE(lfih%conf(i)%val(outgeo%nlat+2))
 delta = -outgeo%dlat/2._jprb
 lfih%conf(i)%val(1) = TRANSFER(REAL(delta,JPRD),1_JPRD)
 DO j=1,outgeo%nlat+1
    delta = delta + outgeo%dlat
    lfih%conf(i)%val(j+1) = TRANSFER(REAL(delta,JPRD),1_JPRD)
 ENDDO

 ! Dimensions
 CALL get_lfih_ind('IMAX',i)
 lfih%conf(i)%val = outgeo%nlon
 CALL get_lfih_ind('JMAX',i)
 lfih%conf(i)%val = outgeo%nlat
 CALL get_lfih_ind('DIM_FULL',i)
 lfih%conf(i)%val = outgeo%nlon*outgeo%nlat

 CALL get_lfih_ind('DIM_NATURE',i)
 IF ( i > 0 ) lfih%conf(i)%val = inature
 CALL get_lfih_ind('DIM_TOWN',i)
 IF ( i > 0 ) lfih%conf(i)%val = itown
 CALL get_lfih_ind('DIM_SEA',i)
 IF ( i > 0 ) lfih%conf(i)%val = isea
 CALL get_lfih_ind('DIM_WATER',i)
 IF ( i > 0 ) lfih%conf(i)%val = iwater

 !
 ! Check the different tiles by checking existance and value of some parameters
 ! May not be bomb proof but otherwise we need to setup full surfex environment
 !
 
 !
 ! Open the file
 !

 CALL fmopen(TRIM(outfile),'NEW',lfilog,0,1,5,irec,iret)

 IF (iret /= 0 ) THEN
    WRITE(6,*)'Could not open ',TRIM(outfile),iret
    CALL abort
 ENDIF

 WRITE(6,*)'Writing to:',TRIM(outfile)

 !
 ! Write header
 !
 DO i=1,lfih%nc
   ilen = SIZE(lfih%conf(i)%val)
   IF ( ilen == 0 ) CYCLE
   ilenc = LEN(lfih%conf(i)%com)
   CALL fm_writ(TRIM(outfile),lfih%conf(i)%txt, &
        lfilog,ilen,                            &
        lfih%conf(i)%val,0,ilenc,               &
        lfih%conf(i)%com,iret)
 ENDDO

 RETURN

END SUBROUTINE makelfi

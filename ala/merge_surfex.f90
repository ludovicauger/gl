SUBROUTINE merge_surfex(infile,nreadkey,intpgeo,outgeo,allfld,seamap)
 
 !
 ! Interpolation of SURFEX SST/SIC
 !
 ! David Lindstedt, SMHI 2017
 !

 ! Modules

 USE glkind,         ONLY : jpim,jprb
 USE typez,          ONLY : geometry,grib_api_key
 USE grib_api_list,  ONLY : glist, init_grib_api_key
 USE interpol,       ONLY : setup_interpol,setup_weights,interpolate, &
                            missing_data
 USE namelist_control, ONLY : order,printlev,rmisval,                 &
                              input_format, use_saved_cadre

 IMPLICIT NONE

 ! Input
 CHARACTER(LEN=*),   INTENT(IN)    :: infile
 INTEGER(KIND=jpim), INTENT(IN)    :: nreadkey
 TYPE (geometry),    INTENT(IN)    :: intpgeo,outgeo
 REAL(KIND=jprb),    INTENT(INOUT) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)
 LOGICAL,            INTENT(IN)    :: seamap(intpgeo%nlon,intpgeo%nlat)

 ! Local

 INTEGER, PARAMETER :: nsfxkey=2

 INTEGER(KIND=jpim) :: i,j,jj,iret,  &
            ksst,kice,               &
            mr,gid,iis,iie,          &
            fillpoint(2)

 REAL(KIND=jprb)   :: wx,wy,fmin,fmax,fmean,fstd

 REAL(KIND=jprb), ALLOCATABLE :: fullfld(:,:,:),rdum(:,:),sfxfld(:,:,:)

 LOGICAL, ALLOCATABLE :: ltmp(:,:), mask1(:,:),mask2(:,:)

 LOGICAL :: lwrap = .FALSE.

 TYPE (grib_api_key) :: sfxkey(nsfxkey)
 TYPE (geometry) :: ingeo,filegeo

 ! ----------------------------------------------------------------


 !
 ! Open infile in order to get geometry and fill file index
 !

 WRITE(6,*)
 WRITE(6,*)'This is the SURFEX SST converter'
 input_format='FA'
 gid = -1
 use_saved_cadre = .FALSE.
 CALL aopen(gid,infile)

 ! Copy geometric information
 ingeo   = glist(gid)%geo
 filegeo = glist(gid)%geo

 !
 ! Allocate and initialize fields
 !

 ALLOCATE(fullfld(ingeo%nlon,ingeo%nlat,nsfxkey),    &
           sfxfld(outgeo%nlon,outgeo%nlat,nsfxkey))

  sfxfld = 0._jprb
 fullfld = 0._jprb

 iis = 1
 iie = 2

 CALL init_grib_api_key(nsfxkey,sfxkey)

 !
 ! setup sfxkey%faname
 !
 sfxkey(iis:iie)%faname = (/ &                                                                        
     'SFX.SIC        ',&
     'SFX.SST        '/)
 sfxkey(iis:iie)%nnn    = 0

 !
 ! Read SST, SIC
 !

 kice=1
 ksst=2

 DO j=1,nsfxkey                                                                
                                                                               
    !                                  
    ! Read from file                                                            
    !                                                                           
                                                                                
    CALL aread(gid,filegeo%nlon,filegeo%nlat,sfxkey(j),  &                     
            fullfld(1:filegeo%nlon,1:filegeo%nlat,j))                        
                                                                                
    IF ( sfxkey(j)%pos == -1 .OR. sfxkey(j)%pos == -99 ) THEN                 
                                                                                
       sfxkey(j)%tri = 1                                                        
       CALL aread(gid,filegeo%nlon,filegeo%nlat,sfxkey(j),  &                   
                  fullfld(1:filegeo%nlon,1:filegeo%nlat,j))                      
                                                                                
       IF ( sfxkey(j)%pos == -1 .OR. sfxkey(j)%pos == -99 ) THEN               
          CALL print_grib_api_key('Could not find:',sfxkey(j))                   
          CALL abort                                                              
       ENDIF                                                                     
                                                                                
    ENDIF                                                                       
                                                                                
    IF ( lwrap ) CALL wrap_field(filegeo,ingeo,nsfxkey,j,fullfld)              
                                                                                
ENDDO                                                                          
                                                                                    
CALL aclose(gid,input_format,'READ',iret) 

!
! Setup interpolation
!

IF (printlev > 1 ) THEN
    WRITE(6,*)
    WRITE(6,*)'Prepare for interpolation'
    WRITE(6,*)
ENDIF

! Setup the interpolation weights
order=1
ALLOCATE(ltmp(ingeo%nlon,ingeo%nlat))
CALL setup_interpol(ingeo,intpgeo)

! Define interpolation mask ltmp from missing SST (rmisval)
ltmp = ( ABS(fullfld(1:ingeo%nlon,1:ingeo%nlat,ksst)-rmisval) > 1._jprb )
CALL setup_weights(order,intpgeo,ingeo,ltmp)

DO j = 1,2

    WRITE(6,*)'Interpolate ',sfxkey(j)%faname

    FMIN = MINVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    FMAX = MAXVAL(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))
    FMEAN = SUM(fullfld(1:ingeo%nlon,1:ingeo%nlat,j))/  &
          FLOAT(ingeo%nlon*ingeo%nlat)
    WRITE(6,*)'Before interpolation'
    WRITE(6,*)' FMIN =', FMIN, ' FMEAN =', FMEAN, ' FMAX =', FMAX

    sfxfld(:,:,j) = missing_data 
    CALL interpolate(order,                      &
                  ingeo%nlon, ingeo%nlat,fullfld(:,:,j), &
                  intpgeo%nlon,intpgeo%nlat,             &
                  sfxfld(1:intpgeo%nlon,1:intpgeo%nlat,j))

    FMIN = MINVAL(sfxfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
    FMAX = MAXVAL(sfxfld(1:intpgeo%nlon,1:intpgeo%nlat,j))
    FMEAN = SUM(sfxfld(1:intpgeo%nlon,1:intpgeo%nlat,j))/  &
          FLOAT(intpgeo%nlon*intpgeo%nlat)
    WRITE(6,*)'After interpolation'
    WRITE(6,*)' FMIN =', FMIN, ' FMEAN =', FMEAN, ' FMAX =', FMAX

 ENDDO

 DEALLOCATE(ltmp,fullfld)

 ! Fill SST field along coast

 fillpoint = (/kice,ksst/)
 ALLOCATE(rdum(intpgeo%nlon,intpgeo%nlat), &
         mask1(intpgeo%nlon,intpgeo%nlat), &
         mask2(intpgeo%nlon,intpgeo%nlat))

 mr = -1
 WRITE(6,*) 'Call fill_missing to fill data gaps, mr<0 ==> fill all gaps'
 WRITE(6,*) 'Max radius to search for valid data points: mr =', mr        

 DO j=1,2

   jj = fillpoint(j)
   WRITE(6,*)'Fill missing data for ',sfxkey(jj)%faname

   ! Mask 1 tells you where you have your missing data
   ! Mask 2 tells which data you can use when searching

   mask1 = .TRUE.
   mask2 = .FALSE.
   WHERE( ABS(sfxfld(1:intpgeo%nlon,1:intpgeo%nlat,jj)-missing_data) < 1._jprb .AND. seamap )
     mask1 = .FALSE.
   ENDWHERE
   WHERE( ABS(sfxfld(1:intpgeo%nlon,1:intpgeo%nlat,jj)-missing_data) > 1._jprb )
     mask2 = .TRUE.
   ENDWHERE

   CALL fill_missing(intpgeo%nlon,intpgeo%nlat,mr,                           &
                     mask1,mask2,sfxfld(1:intpgeo%nlon,1:intpgeo%nlat,jj),   &
                     rdum,.FALSE.,1.0_jprb,.TRUE.,1)

   WHERE( .NOT. seamap ) 
     sfxfld(1:intpgeo%nlon,1:intpgeo%nlat,jj) = missing_data
   ENDWHERE

   !CALL calc_fld_stat(intpgeo%nlon,intpgeo%nlat, &
   !                   sfxfld(intpgeo%nlon,intpgeo%nlat,jj),&
   !                   missing_data,fmin,fmean,fmax,fstd,.TRUE.)
   !
   !WRITE(6,*)'After filling missing data'
   !WRITE(6,*)' FMIN =', fmin, ' FMEAN =', fmean, ' FMAX =', fmax

 ENDDO

 allfld(:,:,1:2) = sfxfld(:,:,1:2)

 DEALLOCATE(mask1,mask2)
 DEALLOCATE(rdum,sfxfld)

 RETURN

END SUBROUTINE merge_surfex

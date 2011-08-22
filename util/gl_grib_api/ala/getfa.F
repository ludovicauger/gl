#ifdef NOTYETFIXED
      SUBROUTINE GETFA(NLEV,NX,NY,FIS,PS,T,Q,u,v,ts,
     x                 t2m,rh2m,u10m,v10m,gust,accprl,accprc,
     x                 ntotal,mask,land_limit,
     x                 key,
     x                 AFULL,BFULL,AHALF,BHALF,
     x                 err_ind,found_lsm,
     x                 fid,larome)
C

      USE glkind, ONLY: jpim,jprb
      USE typez
      USE GRIBLIST
      USE SPECTRAL

      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
C    0.1  INPUT AND OUTPUT PARAMETERS
C
      INTEGER(KIND=jpim) ntyp
      PARAMETER(ntyp=5)
      INTEGER(KIND=jpim) NLEV,NX,NY
      LOGICAL LAROME
      REAL(KIND=jprb) FIS(NX,NY),         PS(NX,NY),
     X       T(NX,NY,NLEV),     Q(NX,NY,NLEV),
     X       u(NX,NY,NLEV),     v(NX,NY,NLEV),
     x      ts(nx,ny),
     x     t2m(nx,ny),        rh2m(nx,ny),
     x    u10m(nx,ny),       v10m(nx,ny),
     x  accprl(nx,ny),     accprc(nx,ny),
     x  ntotal(nx,ny),     gust(nx,ny),
     x    work(nx,ny)

      REAL(KIND=jprb), ALLOCATABLE :: fldwrk(:,:)
      REAL(KIND=jprb), ALLOCATABLE :: fldwrk1(:,:)

      REAL(KIND=jprb)    AFULL(NLEV),BFULL(NLEV),
     x        AHALF(nlev+1),BHALF(nlev+1),land_limit,
     x        err_ind
      INTEGER(KIND=jpim) fid,ibari,ibari2

      LOGICAL :: mask(nx,ny),found_lsm

      TYPE(grib_api_key ) :: key

      CHARACTER(LEN=7) :: cunit

C
C-----------------------------------------------------------------------
C
C    0.3  LOCAL DECLARATIONS
C
      INTEGER(KIND=jpim) ILEV,IERR
C
C-------------------------------------------------------------------
C
C
C*    3.0   INITIALIZE LOCAL CONSTANTS
C
C
C-----------------------------------------------------------------------
C
C*    4.0   OPEN THE FIELD DATA BASE FILE
C
!     CALL OPENFA(LUNARC,'fort.10',geo,key,knrec)
      
      cunit='fort.10'
      WRITE(cunit(6:7),'(I2.2)')lunarc
      CALL faitou(ierr,lunarc,.true.,cunit,'OLD',
     +     .true.,.true.,0,ibari,ibari2,'ALD')
      CALL lfinim(ierr,lunarc,0)         ! lower print level
      CALL lfimst(ierr,lunarc,0)         ! do not print stats

      ! We use glist(gid)%geo since modgeo is modified
      IF (do_spectral) CALL setup_spectral(glist(gid)%geo)
C
C-----------------------------------------------------------------------
C
C*     5.0   READ MODEL LEVEL DATA AND SURFACE DATA
      ALLOCATE(fldwrk(glist(gid)%geo%nlon,glist(gid)%geo%nlat))
      ALLOCATE(fldwrk1(glist(gid)%geo%nlon,glist(gid)%geo%nlat))
C
C     Remember that nx = nlon - nlon_e
C     Remember that ny = nlat - nlat_e
C
C*             5.1  READ FIS
C
      IF ( any ( abs (fis(:,:) - err_ind) < 1.e-6_jprb)) THEN
         key%faname = 'SPECSURFGEOPOTEN'
         key%levtype = 'surface'
         key%shortname = 006
         key%level = 000
         CALL print_grib_api_key('Try',key)
         CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
         IF ( key%pos == -1 ) THEN
           fis = err_ind
         ELSE
           fis = fldwrk(1:nx,1:ny)
         ENDIF
      ENDIF
C
C
C*             5.2  READ PS
C
      IF ( any ( abs (ps(:,:) - err_ind) < 1.e-6_jprb)) THEN
         key%faname = '#'
         key%levtype = 'surface'
         key%shortname = 001
         key%level = 000
         CALL print_grib_api_key('Try',key)
         CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
         IF ( key%pos == -1 ) THEN
            ps = err_ind
         ELSE
            ps = fldwrk(1:nx,1:ny)
            IF (MAXVAL(ps) < 100._jprb ) ps = EXP(ps)
         ENDIF
      ENDIF
C
C
C*              5.3  READ MODEL LEVEL FIELDS
C
      IF ( any ( abs (t(:,:,1) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = '#'
      KEY%levtype = 'hybrid'
      DO 500 ILEV=1,NLEV
         KEY%level = ILEV
C
C
C*                5.3.3  TEMPERATURE
C
      key%faname = '#'
      key%shortname = 011
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)

      IF ( key%pos == -1 ) THEN
         WRITE(6,*)'No model level data found in getfa'
         CALL ABORT
      ENDIF

      T(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.4  HUMIDITY
C
      key%faname = '#'
      key%shortname = 051
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      Q(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.3  U COMPONENT
C
      key%faname = '#'
      key%shortname = 0'u'
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      U(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.4  V COMPONENT
C
      key%faname = '#'
      key%shortname = 0'v'
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      V(:,:,ILEV) = fldwrk(1:nx,1:ny)
C

  500 CONTINUE
      ENDIF
C
C*             5.4  2 metre temperature
C
      IF ( any ( abs (t2m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 011
      key%level = 002
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         T2M = err_ind
      ELSE
         T2M = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF
C
C
C*             5.5  2 metre relative humidity
C
      IF ( any ( abs (rh2m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 052
      key%level = 002
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         RH2M = err_ind
      ELSE
         RH2M = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF

C
C*             5.6  10 metre u wind component
C
      IF ( any ( abs (u10m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 0'u'
      key%level = 010
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         U10M = err_ind
      ELSE
         U10M = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF
C
C
C*             5.7  10 metre v wind component
C
      IF ( any ( abs (v10m(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 0'v'
      key%level = 010
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         V10M = err_ind
      ELSE
         V10M = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF
C
      IF ( LAROME ) THEN
         ACCPRC = 0.
C
C*              5.8.1 accumulated rainfall
C
         key%faname = 'SURFACCPLUIE'
c        key%levtype = 'surface'
c        key%shortname = 061
c        key%level = 457
         CALL print_grib_api_key('Try',key)
         CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
         IF ( key%pos == -1 ) THEN
            ACCPRL = err_ind
            WRITE(6,*)'no value from 061'
         ELSE
            ACCPRL = fldwrk(1:nx,1:ny)
C
C*             5.8.2 accumulated snow
C
            key%faname = 'SURFACCNEIGE'
c           #key%levtype = 'surface'
c           #key%shortname = 062
c           #key%level = 457
            CALL print_grib_api_key('Try',key)
            CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
            ACCPRL = ACCPRL + fldwrk(1:nx,1:ny)
   
C
C*             5.8.3 accumulated graupel
C
            key%faname = 'SURFACCGRAUPEL'
c           #key%levtype = 'surface'
c           #key%shortname = 063
c           #key%level = 457
            CALL print_grib_api_key('Try',key)
            CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
            ACCPRL = ACCPRL + fldwrk(1:nx,1:ny)
   
         ENDIF


      ELSE
C
C*             5.8.1 large scale precipitation
C
      IF ( any ( abs (accprl(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 062
      key%level = 000
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         ACCPRL = err_ind
      ELSE
         ACCPRL = fldwrk(1:nx,1:ny)
C
C*             5.8.2  large scale snow
C
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 079
      key%level = 000
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         ACCPRL = err_ind
      ELSE
         ACCPRL = ACCPRL + fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF
      ENDIF
C 
C*             5.9.1  convective precipitation
C
      IF ( any ( abs (accprc(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 063
      key%level = 000
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         ACCPRC = err_ind
      ELSE
         ACCPRC = fldwrk(1:nx,1:ny)
C
C*             5.9.2 Convective snow
C
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 078
      key%level = 000
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF ( key%pos == -1 ) THEN
         ACCPRC = err_ind
      ELSE
         ACCPRC = ACCPRC + fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF
      ENDIF


      ENDIF
C
C
C*             5.x LSM
C
      IF ( .NOT. found_lsm ) THEN
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 081
      key%level = 000
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF (key%pos /= -1 ) THEN
         work = fldwrk(1:nx,1:ny)
         mask = ( work >= land_limit )
         found_lsm = .TRUE.
      ENDIF
      ENDIF

C
C
C*             5.10  surface temperature
C
      IF ( any ( abs (ts(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%faname = '#'
      key%levtype = 'surface'
      key%shortname = 011
      key%level = 000
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)

      IF (key%pos == -1 ) THEN
         TS = err_ind
      ELSE
         TS = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF

      IF ( any ( abs (ntotal(:,:) - err_ind) < 1.e-6_jprb)) THEN
      key%levtype = 'surface'
      key%faname = '#'
      key%shortname = 071
      key%level = 000
      CALL print_grib_api_key('Try',key)
      CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
      IF (key%pos == -1 ) THEN
         NTOTAL = err_ind
      ELSE
      NTOTAL = fldwrk(1:nx,1:ny)
      ENDIF
      ENDIF
C
C*             5.11  wind gust
C
      IF ( any ( abs (gust(:,:) - err_ind) < 1.e-6_jprb)) THEN

        key%faname = 'CLSU.RAF.MOD.XFU'
c       key%levtype = 'surface'
c       key%shortname = 162
c       key%level = 010
        CALL print_grib_api_key('Try',key)
        CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk)
        IF ( key%pos == -1 ) THEN
           gust = err_ind
        ELSE
          key%faname = 'CLSV.RAF.MOD.XFU'
c         key%levtype = 'surface'
c         key%shortname = 163
c         key%level = 010
          CALL print_grib_api_key('Try',key)
          CALL FREAD(LUNARC,glist(gid)%geo%nlon,glist(gid)%geo%nlat,KEY,fldwrk1)
          IF ( key%pos == -1 ) THEN
             gust = err_ind
          ELSE
             gust(:,:) = sqrt(fldwrk(:,:)**2+fldwrk1(:,:)**2)
          ENDIF
        ENDIF

      ENDIF
C
C-----------------------------------------------------------------------
C
C*      6.0 CLOSE THE FIELD DATA BASE FILE
C
      CALL lfifer(IERR,LUNARC,' ')
          
C
C-----------------------------------------------------------------------
C
C*      7.0 EXTRACT DDR INFORMATION
C
C
      AHALF = glist(gid)%ahalf
      BHALF = glist(gid)%bhalf

c
      DO ilev=nlev,1,-1
         afull(ilev) = 0.5_jprb * SUM(ahalf(ilev:ilev+1))
         bfull(ilev) = 0.5_jprb * SUM(bhalf(ilev:ilev+1))
      ENDDO

c
C-----------------------------------------------------------------------
C
      DEALLOCATE(fldwrk)
      DEALLOCATE(fldwrk1)

      RETURN
      END
#endif

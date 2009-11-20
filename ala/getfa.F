#ifdef ALADIN
      SUBROUTINE GETFA(NLEV,NX,NY,FIS,PS,T,Q,u,v,ts,
     x                  t2m,rh2m,u10m,v10m,accprl,accprc,
     x                  qs,sn,z0,ntotal,mask,land_limit,
     x                  key,
     X                  AFULL,BFULL,AHALF,BHALF,
     X                  LUNARC,LISBA)
C

      USE glkind, ONLY: jpim,jprb
      USE TYPES
      USE GRIBLIST
      USE SPECTRAL

      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
C    0.1  INPUT AND OUTPUT PARAMETERS
C
      INTEGER(KIND=jpim) ntyp,ityp
      PARAMETER(ntyp=5)
      INTEGER(KIND=jpim) NLEV,NX,NY
      REAL(KIND=jprb) FIS(NX,NY),         PS(NX,NY),
     X       T(NX,NY,NLEV),     Q(NX,NY,NLEV),
     X       u(NX,NY,NLEV),     v(NX,NY,NLEV),
     x      ts(nx,ny),
     x     t2m(nx,ny),        rh2m(nx,ny),
     x    u10m(nx,ny),       v10m(nx,ny),
     x  accprl(nx,ny),     accprc(nx,ny),
     x      qs(nx,ny),         sn(nx,ny),
     x      z0(nx,ny),     ntotal(nx,ny),
     x  twork(nx,ny,ntyp),fwork(nx,ny,ntyp),work(nx,ny)

      REAL(KIND=jprb), ALLOCATABLE :: fldwrk(:,:)

      REAL(KIND=jprb)    AFULL(NLEV),BFULL(NLEV),
     x        AHALF(nlev+1),BHALF(nlev+1),land_limit
      INTEGER(KIND=jpim) LUNARC,KNREC,ibari,ibari2
      LOGICAL LISBA

      LOGICAL :: mask(nx,ny)

      TYPE(gribkey ) :: key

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
      CALL faitou(ierr,lunarc,.true.,'fort.10','OLD',
     +     .true.,.true.,0,ibari,ibari2,'ALD')
      CALL lfinim(ierr,lunarc,0)         ! lower print level
      CALL lfimst(ierr,lunarc,0)         ! do not print stats

      ! We use glist%geo since modgeo is modified
      IF (do_spectral) CALL setup_spectral(glist%geo)
C
C-----------------------------------------------------------------------
C
C*     5.0   READ MODEL LEVEL DATA AND SURFACE DATA
      ALLOCATE(fldwrk(glist%geo%nlon,glist%geo%nlat))
C
C     Remember that nx = nlon - nlon_e
C     Remember that ny = nlat - nlat_e
C
C*             5.1  READ FIS
C
      key%name = 'SPECSURFGEOPOTEN'
      key%TTT = 105
      key%ppp = 006
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      FIS = fldwrk(1:nx,1:ny)
C
C
C*             5.2  READ PS
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 001
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      PS = fldwrk(1:nx,1:ny)
      IF (MAXVAL(PS) < 100. ) PS = EXP(ps)
C
C
C*              5.3  READ MODEL LEVEL FIELDS
C
      key%name = '#'
      KEY%TTT = 109
      DO 500 ILEV=1,NLEV
         KEY%LLL = ILEV
C
C
C*                5.3.3  TEMPERATURE
C
      key%name = '#'
      key%ppp = 011
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      T(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.4  HUMIDITY
C
      key%name = '#'
      key%ppp = 051
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      Q(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.3  U COMPONENT
C
      key%name = '#'
      key%ppp = 033
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      U(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.4  V COMPONENT
C
      key%name = '#'
      key%ppp = 034
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      V(:,:,ILEV) = fldwrk(1:nx,1:ny)
C

  500 CONTINUE
C
C*             5.4  2 metre temperature
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 011
      key%lll = 002
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      T2M = fldwrk(1:nx,1:ny)
C
C
C*             5.5  2 metre relative humidity
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 052
      key%lll = 002
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      RH2M = fldwrk(1:nx,1:ny)

C
C*             5.6  10 metre u wind component
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 033
      key%lll = 010
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      U10M = fldwrk(1:nx,1:ny)
C
C
C*             5.7  10 metre v wind component
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 034
      key%lll = 010
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      V10M = fldwrk(1:nx,1:ny)
C
C
C*             5.8.1 large scale precipitation
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 062
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      ACCPRL = fldwrk(1:nx,1:ny)
C
C*             5.8.2  large scale snow
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 079
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      ACCPRL = ACCPRL + fldwrk(1:nx,1:ny)
C 
C*             5.9.1  convective precipitation
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 063
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      ACCPRC = fldwrk(1:nx,1:ny)
C
C*             5.9.2 Convective snow
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 078
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      ACCPRC = ACCPRC + fldwrk(1:nx,1:ny)
C
C
C*             5.x LSM
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 081
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      work = fldwrk(1:nx,1:ny)
      mask = ( work >= land_limit )

C
C
C*             5.10  surface temperature
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 011
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      TS = fldwrk(1:nx,1:ny)

      IF (key%pos == -1 ) THEN

         DO ITYP=1,NTYP
            key%name = '#'
            key%TTT = 105
            key%ppp = 081
            key%lll = 900 + ITYP
            CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
            fwork(:,:,ityp) = fldwrk(1:nx,1:ny)
         ENDDO

         DO ITYP=1,NTYP
            key%name = '#'
            key%TTT = 105
            key%ppp = 011
            key%lll = 900 + ITYP
            CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
            twork(:,:,ityp) = fldwrk(1:nx,1:ny)
         ENDDO

         CALL GRWEIGHT(NX,NY,NTYP,1,1,1,1,1,99.,
     $                 TWORK,TS,FWORK,WORK)

      ENDIF

      key%name = '#'
      key%TTT = 105
      key%ppp = 066
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      SN = fldwrk(1:nx,1:ny)

      IF (key%pos == -1 ) THEN

         DO ITYP=1,NTYP
            key%name = '#'
            key%TTT = 105
            key%ppp = 081
            key%lll = 900 + ITYP
            CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
            fwork(:,:,ityp) = fldwrk(1:nx,1:ny)
         ENDDO

         DO ITYP=1,NTYP
            key%name = '#'
            key%TTT = 105
            key%ppp = 066
            key%lll = 900 + ITYP
            CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
            twork(:,:,ityp) = fldwrk(1:nx,1:ny)
         ENDDO

         CALL GRWEIGHT(NX,NY,NTYP,1,1,1,1,1,99.,
     $                 TWORK,SN,FWORK,WORK)

      ENDIF

      key%TTT = 105
      key%name = '#'
      key%ppp = 083
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      Z0 = fldwrk(1:nx,1:ny)

      key%TTT = 105
      key%name = '#'
      key%ppp = 071
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      NTOTAL = fldwrk(1:nx,1:ny)

C
C
C-----------------------------------------------------------------------
C
C*      6.0 CLOSE THE FIELD DATA BASE FILE
C
 1000 CONTINUE
      CALL lfifer(IERR,LUNARC,' ')
          
C
C-----------------------------------------------------------------------
C
C*      7.0 EXTRACT DDR INFORMATION
C
C
      AHALF = glist%ahalf
      BHALF = glist%bhalf

c
      DO ilev=nlev,1,-1
         afull(ilev) = 0.5 * SUM(ahalf(ilev:ilev+1))
         bfull(ilev) = 0.5 * SUM(bhalf(ilev:ilev+1))
      ENDDO

c
C-----------------------------------------------------------------------
C

      RETURN
      END
#endif

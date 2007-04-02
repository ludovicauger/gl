#ifdef ALADIN
      SUBROUTINE GETAROME(NLEV,NX,NY,FIS,PS,T,Q,u,v,ts,
     x                    t2m,q2m,rh2m,u10m,v10m,accprl,accprc,
     x                    qs,sn,z0,ntotal,mask,land_limit,
     x                    key,
     X                    AFULL,BFULL,AHALF,BHALF,
     X                    LUNARC,ERR_IND)
C

      USE TYPES
      USE GRIBLIST
      USE SPECTRAL

      IMPLICIT NONE
C
C-------------------------------------------------------------------
C
C    0.1  INPUT AND OUTPUT PARAMETERS
C
      INTEGER ntyp,ityp
      PARAMETER(ntyp=5)
      INTEGER NLEV,NX,NY

      REAL ERR_IND
      REAL FIS(NX,NY),         PS(NX,NY),
     X       T(NX,NY,NLEV),     Q(NX,NY,NLEV),
     X       u(NX,NY,NLEV),     v(NX,NY,NLEV),
     x      ts(nx,ny),       rh2m(nx,ny),
     x     t2m(nx,ny),        q2m(nx,ny),
     x    u10m(nx,ny),       v10m(nx,ny),
     x  accprl(nx,ny),     accprc(nx,ny),
     x      qs(nx,ny),         sn(nx,ny),
     x      z0(nx,ny),     ntotal(nx,ny),
     x  twork(nx,ny,ntyp),fwork(nx,ny,ntyp),work(nx,ny)

      REAL, ALLOCATABLE :: fldwrk(:,:)

      REAL    AFULL(NLEV),BFULL(NLEV),
     x        AHALF(nlev+1),BHALF(nlev+1),land_limit
      INTEGER LUNARC,LUNARC2,KNREC,ibari,ibari2
      LOGICAL LISBA
      LOGICAL mask(nx,ny)

      TYPE(gribkey ) :: key,local_key

C
C-----------------------------------------------------------------------
C
C    0.3  LOCAL DECLARATIONS
C
      INTEGER ILEV,IERR
C
C-------------------------------------------------------------------
C
C
C*    3.0   INITIALIZE LOCAL CONSTANTS
C
C
C-----------------------------------------------------------------------
C
C
!     Read and open the atmospheric part
!
 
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
      fldwrk  = err_ind
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      FIS = fldwrk(1:nx,1:ny)

C
C Save the date in ALADIN
C We will copy it back later
C

      local_key = key
C
C
C*             5.2  READ PS
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 001
      key%lll = 000
      fldwrk  = err_ind
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      PS = fldwrk(1:nx,1:ny)
      IF (MAXVAL(PS) < 100. ) PS = EXP(ps)
C
C
C*              5.3  READ MODEL LEVEL FIELDS
C
      key%name = '#'
      KEY%TTT = 109
      DO ILEV=1,NLEV
         KEY%LLL = ILEV
C
C
C*                5.3.3  TEMPERATURE
C
         key%name = '#'
         key%ppp = 011
         fldwrk  = err_ind
         CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
         T(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.4  HUMIDITY
C
         key%name = '#'
         key%ppp = 051
         fldwrk  = err_ind
         CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
         Q(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.3  U COMPONENT
C
         key%name = '#'
         key%ppp = 033
         fldwrk  = err_ind
         CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
         U(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
C
C*                5.3.4  V COMPONENT
C
         key%name = '#'
         key%ppp = 034
         fldwrk  = err_ind
         CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
         V(:,:,ILEV) = fldwrk(1:nx,1:ny)
C
      ENDDO

      ! Total cloud cover
      key%name = 'ATMONEBUL.TOTALE'
      fldwrk   = err_ind
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)
      NTOTAL = fldwrk(1:nx,1:ny)

      ! Read land sea mask
C
C
C*             5.x LSM
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 081
      key%lll = 000
      CALL FREAD(LUNARC,glist%geo%nlon,glist%geo%nlat,KEY,fldwrk)

      IF ( key%pos /= -1 ) THEN
         work = fldwrk(1:nx,1:ny)
         mask = ( work > land_limit )
      ELSE
         mask = .TRUE.
      ENDIF


      !
      ! Close input fa file
      !

      CALL lfifer(IERR,LUNARC,' ')

      !
      ! This is the arome part
      !

      lunarc2=lunarc+1
      CALL lfiouv(ierr,lunarc2,.true.,'fort.11','OLD',
     +     .true.,.false.,0,1,knrec)


      DEALLOCATE(fldwrk)
        ALLOCATE(fldwrk(nx,ny))
C
C*             5.4  2 metre temperature
C
      key%name = '#'
      key%ppp = 011
      key%lll = 002
      key%TTT = 105
      fldwrk  = err_ind
      CALL LFIREAD(LUNARC2,NX,NY,KEY,fldwrk)
      T2M = fldwrk
C
C
C*             5.5  2 metre specific humidity
C
      fldwrk = 0.0
      key%name = '#'
      key%ppp = 051
      key%lll = 002
      key%TTT = 105
      fldwrk  = err_ind
      CALL LFIREAD(LUNARC2,NX,NY,KEY,fldwrk)
      Q2M = fldwrk

C
C*             5.5  2 metre relative humidity
C
      fldwrk = 0.0
      key%name = '#'
      key%ppp = 052
      key%lll = 002
      key%TTT = 105
      fldwrk  = err_ind
      CALL LFIREAD(LUNARC2,NX,NY,KEY,fldwrk)
      IF ( key%pos /= -1 ) THEN
         RH2M = fldwrk
      ELSE
         RH2M = err_ind
      ENDIF

C
C*             5.6  10 metre u wind component
C
      key%name = '#'
      key%ppp = 033
      key%lll = 010
      key%TTT = 105
      fldwrk  = err_ind
      CALL LFIREAD(LUNARC2,NX,NY,KEY,fldwrk)
      U10M = fldwrk
C
C
C*             5.7  10 metre v wind component
C
      key%name = '#'
      key%ppp = 034
      key%lll = 010
      key%TTT = 105
      fldwrk  = err_ind
      CALL LFIREAD(LUNARC2,NX,NY,KEY,fldwrk)
      V10M = fldwrk
C
C
C*             5.8.1 large scale precipitation
C
      key%name = '#'
      key%TTT = 105
      key%ppp = 062
      key%lll = 755
      fldwrk  = err_ind
      CALL LFIREAD(LUNARC2,NX,NY,KEY,fldwrk)
      ACCPRL = fldwrk

      key%name = '#'
      key%TTT = 105
      key%ppp = 079
      key%lll = 755
      fldwrk  = err_ind
      CALL LFIREAD(LUNARC2,NX,NY,KEY,fldwrk)
      ACCPRL = ACCPRL + fldwrk

      key%name = '#'
      key%TTT = 105
      key%ppp = 201
      key%lll = 755
      fldwrk  = err_ind
      CALL LFIREAD(LUNARC2,NX,NY,KEY,fldwrk)
      ACCPRL = ACCPRL + fldwrk
      ACCPRC = 0.
C
C
C*             5.10  surface temperature
C
      TS     = T2M
      SN     = 0.
      Z0     = 0.

      CALL lfifer(IERR,LUNARC2,' ')

C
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

C
C    Copy back the date since the AROME dates are useless
C

      key = local_key

      DEALLOCATE(fldwrk)

      RETURN
      END SUBROUTINE GETAROME

#endif

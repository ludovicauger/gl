SUBROUTINE GRID_BICONSERV (KLAT_IN,KLON_IN,PLAT_IN,KIN,&
                         & KLAT_OUT,KLON_OUT,PLAT_OUT,KOUT,&
                         & PFLD_IN,PFLD_OUT,KINTORD,KINTLIM, &
                         & LDPAR,PDELPIN,PDELPOUT)

!    Purpose.
!    --------
!      Conserving biquartic interpolation of grid field from model 
!      resolution to grid defined by input parameter. Assumes the 
!      whole field is in memory. Assumes the field is in density
!      units (upper air fields multiplied by the pressure thickness
!      dp of the layer, surface pressure as ps, not lnps).

!    Explicit arguments:
!    -------------------

!    Input:
!      KLAT_IN  - number of latitude rows of the input grid
!      KLON_IN  - number of longitudes for each row of the input grid
!      PLAT_IN  - latitude (radians) of each row of the input grid
!      KIN      - size of input array
!      KLAT_OUT - number of latitude rows of the output grid
!      KLON_OUT - number of longitudes for each row of the output grid
!      PLAT_OUT - latitude (radians) of each row of the output grid
!      KOUT     - size of output array
!      PFLD_IN  - array of grid values at input resolution
!      KINTORD  - switch for order of interpolation 
!                 (1=linear, 2=qubic, 3=quintic, 2*KINTORD-1 in general)
!      KINTLIM  - switch for interpolation limiter 
!                 (0=off, 1=on)

!    Output:
!      PFLD_OUT - array of interpolated values

!    Optional:
!      LDPAR    - parity for extra-polar calculations
!      PDELPIN  - delta pressure at input  res. (for conserving 3D interp)
!      PDELPOUT - delta pressure at output res. (for conserving 3D interp)

!    Author.
!    -------
!      E. Holm - modification of GRID_BICUBIC by Y.Tremolet

!    Modifications.
!    --------------
!      Original: 27/05/04
!      20050507 Elias Holm: Introduce order and limiter in call and
!                           generalize code for up to quintic interpolation
!        Y.Tremolet    26-Jan-2005 Added optional arguments
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCST, ONLY : RPI

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLAT_IN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON_IN(KLAT_IN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT_IN(KLAT_IN) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLAT_OUT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON_OUT(KLAT_OUT) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT_OUT(KLAT_OUT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KOUT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFLD_IN(KIN)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFLD_OUT(KOUT) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KINTORD
INTEGER(KIND=JPIM),INTENT(IN)    :: KINTLIM 
LOGICAL, OPTIONAL, INTENT(IN) :: LDPAR
REAL(KIND=JPRB), OPTIONAL, INTENT(IN) :: PDELPIN(KIN)
REAL(KIND=JPRB), OPTIONAL, INTENT(IN) :: PDELPOUT(KOUT)

INTEGER(KIND=JPIM) :: IND_IN(KLAT_IN)
INTEGER(KIND=JPIM) :: ILON_IN (1-KINTORD:KLAT_IN+KINTORD)
REAL(KIND=JPRB)    :: ZLAT_IN (1-KINTORD:KLAT_IN+KINTORD)
REAL(KIND=JPRB)    :: ZLON_IN (1-KINTORD:KLAT_IN+KINTORD)
REAL(KIND=JPRB)    :: ZDLAT_IN(1-KINTORD:KLAT_IN+KINTORD)
REAL(KIND=JPRB)    :: ZDLON_IN(1-KINTORD:KLAT_IN+KINTORD)
REAL(KIND=JPRB)    :: ZHLAT_IN(1-KINTORD:KLAT_IN+KINTORD)
REAL(KIND=JPRB)    :: ZHLON_IN(1-KINTORD:KLAT_IN+KINTORD)
INTEGER(KIND=JPIM) :: ILAT_IO (0:KLAT_OUT)
REAL(KIND=JPRB)    :: ZLAT_OUT(0:KLAT_OUT)
REAL(KIND=JPRB)    :: ZDLAT_OUT(1:KLAT_OUT), ZDLON_OUT(1:KLAT_OUT)
REAL(KIND=JPRB)    :: ZHLAT_OUT(1:KLAT_OUT), ZHLON_OUT(1:KLAT_OUT)
REAL(KIND=JPRB)    :: ZFLD_IN(KIN)

INTEGER(KIND=JPIM) :: JLAT, JLON, JNUM, JMAX, JINX, JINY, JINYM
REAL(KIND=JPRB)    :: ZSUM, ZOUT, ZX, ZX2, ZY, ZY2, ZYM, ZYM2
REAL(KIND=JPRB)    :: ZC(0:5)
REAL(KIND=JPRB)    :: ZCM(0:5)
REAL(KIND=JPRB)    :: ZDC, ZDL, ZDLL, ZDR, ZDRR, ZD2L, ZD2LL, ZD2R, ZD2RR
REAL(KIND=JPRB)    :: ZPARITY
REAL(KIND=JPRB), ALLOCATABLE :: ZPRIMX(:,:), ZPRIM(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRID_BICONSERV',0,ZHOOK_HANDLE)

ZPARITY=1.0_JPRB
IF (PRESENT(LDPAR)) THEN
  IF (.NOT.LDPAR) ZPARITY=-1.0_JPRB
ENDIF

IF (PRESENT(PDELPIN)) THEN
  ZFLD_IN(:)=PFLD_IN(:)*PDELPIN(:)
ELSE
  ZFLD_IN(:)=PFLD_IN(:)
ENDIF

!     *    1. INPUT GRID AND FIELD

!*         1.1 Geometry of input grid
!              Assuming N to S field ordering
!              and lat_j = 0.5*(lat_(j+.5) + lat_(j-.5))

ZLAT_IN(0)      = RPI/2.
ZLAT_IN(KLAT_IN)=-RPI/2.
JNUM=1
JMAX=0
DO JLAT=1,KLAT_IN
  IF (JLAT<KLAT_IN) ZLAT_IN(JLAT)=0.5*(PLAT_IN(JLAT)+PLAT_IN(JLAT+1))
  ZDLAT_IN(JLAT)=ZLAT_IN(JLAT-1)-ZLAT_IN(JLAT)
  ILON_IN(JLAT)=KLON_IN(JLAT)
  ZDLON_IN(JLAT)=2.*RPI/ILON_IN(JLAT)
  IND_IN(JLAT)=JNUM
  JNUM=JNUM+ILON_IN(JLAT)
  JMAX=MAX(JMAX,ILON_IN(JLAT))
!              Starting longitude
  ZLON_IN(JLAT)=0.0
!              Scale factors
  ZHLON_IN(JLAT) = (SIN(ZLAT_IN(JLAT-1))-SIN(ZLAT_IN(JLAT)))/ZDLAT_IN(JLAT)
  ZHLAT_IN(JLAT) = 1.
ENDDO

!          1.1.1 Extension over poles

DO JINY = 1, KINTORD
  ILON_IN(1-JINY)       =ILON_IN(JINY)
  ILON_IN(KLAT_IN+JINY) =ILON_IN(KLAT_IN+1-JINY)
  ZDLAT_IN(1-JINY)      =ZDLAT_IN(JINY)
  ZDLAT_IN(KLAT_IN+JINY)=ZDLAT_IN(KLAT_IN+1-JINY)
  ZDLON_IN(1-JINY)      =ZDLON_IN(JINY)
  ZDLON_IN(KLAT_IN+JINY)=ZDLON_IN(KLAT_IN+1-JINY)

  ZLAT_IN(1-JINY)       = RPI/2.+ZLAT_IN(0)-ZLAT_IN(JINY-1)
  ZLAT_IN(KLAT_IN+JINY) =-RPI/2.+ZLAT_IN(KLAT_IN)-ZLAT_IN(KLAT_IN-JINY)
!              Starting longitude for extension over the poles for 
!              even ILON_IN is 0., and for
!              odd ILON_IN shift by half a gridcell to -RPI/ILON_IN.
  ZLON_IN(1-JINY)       = ZLON_IN(JINY)&
                        &-MOD(ILON_IN(1-JINY),2)*RPI/ILON_IN(1-JINY)
  ZLON_IN(KLAT_IN+JINY) = ZLON_IN(KLAT_IN+1-JINY)&
                        &-MOD(ILON_IN(KLAT_IN+JINY),2)&
                        & *RPI/ILON_IN(KLAT_IN+JINY)
!              Scale factors
  ZHLON_IN(1-JINY)      = ZHLON_IN(JINY)
  ZHLON_IN(KLAT_IN+JINY)= ZHLON_IN(KLAT_IN+1-JINY)
  ZHLAT_IN(1-JINY)      = ZHLAT_IN(JINY)
  ZHLAT_IN(KLAT_IN+JINY)= ZHLAT_IN(KLAT_IN+1-JINY)
ENDDO

!*         1.2 Primitive function of input field with respect to longitude
!              Valid at grid-cell longitude boundaries.
!              Make an extension zone of +/-KINTORD grid-cells for 
!              interpolation.
!              The extension over the poles shifts fields by RPI.

ALLOCATE(ZPRIMX(1-KINTORD:JMAX+KINTORD,1-KINTORD:KLAT_IN+KINTORD))
DO JLAT=1,KLAT_IN
  ZSUM=0.
  DO JLON=1,ILON_IN(JLAT)
    ZSUM=ZSUM+ZFLD_IN(IND_IN(JLAT)-1+JLON)&
        &     *ZHLON_IN(JLAT)*ZHLAT_IN(JLAT)*ZDLON_IN(JLAT)
    ZPRIMX(JLON,JLAT)=ZSUM
  ENDDO
ENDDO

!          1.2.1 The extension over the poles shifts fields by RPI.

DO JINY = 1, KINTORD
  ZSUM=0.
  DO JLON=1,ILON_IN(1-JINY)
    JINX = 1 + MOD( ILON_IN(1-JINY)/2 + JLON - 1, ILON_IN(1-JINY) )
    ZSUM=ZSUM+ZFLD_IN(IND_IN(JINY)-1+JINX)*ZPARITY&
        &     *ZHLON_IN(1-JINY)*ZHLAT_IN(1-JINY)*ZDLON_IN(1-JINY)
    ZPRIMX(JLON,1-JINY) = ZSUM
  ENDDO
  ZSUM=0.
  DO JLON=1,ILON_IN(KLAT_IN+JINY)
    JINX = 1+MOD( ILON_IN(KLAT_IN+JINY)/2 + JLON - 1, ILON_IN(KLAT_IN+JINY) )
    ZSUM=ZSUM+ZFLD_IN(IND_IN(KLAT_IN+1-JINY)-1+JINX)*ZPARITY&
        &     *ZHLON_IN(KLAT_IN+JINY)*ZHLAT_IN(KLAT_IN+JINY)&
        &     *ZDLON_IN(KLAT_IN+JINY)
    ZPRIMX(JLON,KLAT_IN+JINY) = ZSUM
  ENDDO
ENDDO

!          1.2.2 Extension in x-direction

DO JINX = 1, KINTORD
  DO JLAT=1-KINTORD,KLAT_IN+KINTORD
    ZPRIMX(1-JINX            ,JLAT) =-ZPRIMX(ILON_IN(JLAT),JLAT)&
                                    &+ZPRIMX(ILON_IN(JLAT)+1-JINX,JLAT)
    ZPRIMX(ILON_IN(JLAT)+JINX,JLAT) = ZPRIMX(ILON_IN(JLAT),JLAT)&
                                    &+ZPRIMX(JINX,JLAT)
  ENDDO
ENDDO

!     *    2. OUTPUT GRID AND FIELD

!*         2.1 Geometry of output grid
!              Output grid can be finer or coarser than input grid.
!              Therefore dimensioning [KLAT_IN/KLAT_OUT]+2*(KINTORD+1)
!              to allow for 2*KINTORD-1 order interpolation of primitive
!              function wrt latitude at top and bottom of grid-cell
!              boundaries (output latitudes).

ZLAT_OUT(0)       = RPI/2.
ZLAT_OUT(KLAT_OUT)=-RPI/2.
ILAT_IO(0)=0
JMAX=0
DO JLAT=1,KLAT_OUT
  IF (JLAT<KLAT_OUT) ZLAT_OUT(JLAT)=0.5*(PLAT_OUT(JLAT)+PLAT_OUT(JLAT+1))
  ZDLAT_OUT(JLAT)=ZLAT_OUT(JLAT-1)-ZLAT_OUT(JLAT)
  ZDLON_OUT(JLAT)=2.*RPI/KLON_OUT(JLAT)
  JMAX=MAX(JMAX,KLON_OUT(JLAT))
  ILAT_IO(JLAT)=0
  DO WHILE (ZLAT_IN(ILAT_IO(JLAT)) > ZLAT_OUT(JLAT))
    ILAT_IO(JLAT)=ILAT_IO(JLAT)+1
  ENDDO
  ILAT_IO(JLAT)=ILAT_IO(JLAT)-1
!              Scale factors
  ZHLON_OUT(JLAT) = (SIN(ZLAT_OUT(JLAT-1))-SIN(ZLAT_OUT(JLAT)))/ZDLAT_OUT(JLAT)
  ZHLAT_OUT(JLAT) = 1.
ENDDO

ALLOCATE(ZPRIM(0:JMAX,-KINTORD:KLAT_IN/KLAT_OUT+KINTORD+1))

!*         2.2 Interpolation of primitive function

JNUM=0
DO JLAT=1, KLAT_OUT

!          2.2.1 Interpolation to cell boundaries in x-direction (
!                Make primitive function wrt y at x-cell boundaries

  DO JLON=0,JMAX
    ZPRIM(JLON,-KINTORD)=0.
  ENDDO
  DO JINY=ILAT_IO(JLAT-1)-KINTORD+1,ILAT_IO(JLAT)+KINTORD
    DO JLON=0,KLON_OUT(JLAT)
      ZOUT=JLON*ZDLON_OUT(JLAT)-ZLON_IN(JINY)
      JINX=INT(ZOUT/ZDLON_IN(JINY))
      ZX=-1.+2.*(ZOUT-JINX*ZDLON_IN(JINY))/ZDLON_IN(JINY)
      ZX2=ZX*ZX

      ZC(:)=0.
      ZDC    = ZPRIMX(JINX+1,JINY)-ZPRIMX(JINX  ,JINY)
      ZC(0)  = (ZPRIMX(JINX+1,JINY)+ZPRIMX(JINX  ,JINY))/2.
      ZC(1)  = ZDC/2.
      IF (KINTORD >= 2) THEN
        ZDR  = ZPRIMX(JINX+2,JINY)-ZPRIMX(JINX+1,JINY)
        ZDL  = ZPRIMX(JINX  ,JINY)-ZPRIMX(JINX-1,JINY)
        ZD2R = ZDR-ZDC
        ZD2L = ZDC-ZDL
        ZC(2)= (ZD2R+ZD2L)/16.
        ZC(3)= (ZD2R-ZD2L)/48.
      ENDIF
      IF (KINTORD >= 3) THEN
        ZDRR = ZPRIMX(JINX+3,JINY)-ZPRIMX(JINX+2,JINY)
        ZDLL = ZPRIMX(JINX-1,JINY)-ZPRIMX(JINX-2,JINY)
        ZD2RR= ZDRR-ZDR
        ZD2LL= ZDL-ZDLL
        ZC(4)= (ZD2RR-ZD2R+ZD2L-ZD2LL)/768.
        ZC(5)= (ZD2RR-3.*ZD2R+3.*ZD2L-ZD2LL)/3848.
      ENDIF
!                Interpolation
      ZPRIM(JLON,JINY-ILAT_IO(JLAT-1))=   (           ZC(0)+ZC(1)*ZX     &
                                      &    +(ZX2-1.)*(ZC(2)+ZC(3)*ZX     &
                                      &    +(ZX2-9.)*(ZC(4)+ZC(5)*ZX)) ) &
                                      &  *ZDLAT_IN(JINY)                 &
!                Primitive function
                                      & + ZPRIM(JLON,JINY-ILAT_IO(JLAT-1)-1)
    ENDDO
  ENDDO

!          2.2.2 Interpolation PF to cell boundaries in y-direction
!                Take difference of primitive function to get
!                line integral over x-cell boundary

  DO JLON=0,KLON_OUT(JLAT)
!                Interpolation PFXY coefficients NE corner of cell
    JINY=ILAT_IO(JLAT)-ILAT_IO(JLAT-1)
    ZY=-1.+2.*(-ZLAT_OUT(JLAT)+ZLAT_IN(ILAT_IO(JLAT))) &
      &      /ZDLAT_IN(ILAT_IO(JLAT)+1)
    ZY2=ZY*ZY

    ZC(:)=0.
    ZDC  = (ZPRIM(JLON,JINY+1)-ZPRIM(JLON,JINY  ))
    ZC(0)  =(ZPRIM(JLON,JINY+1)+ZPRIM(JLON,JINY))/2.
    ZC(1)  = ZDC/2.
    IF (KINTORD >= 2) THEN
      ZDR  = (ZPRIM(JLON,JINY+2)-ZPRIM(JLON,JINY+1))
      ZDL  = (ZPRIM(JLON,JINY  )-ZPRIM(JLON,JINY-1))
      ZD2R = ZDR-ZDC
      ZD2L = ZDC-ZDL
      ZC(2)  = (ZD2R+ZD2L)/16.
      ZC(3)  = (ZD2R-ZD2L)/48.
    ENDIF
    IF (KINTORD >= 3) THEN
      ZDRR = (ZPRIM(JLON,JINY+3)-ZPRIM(JLON,JINY+2))
      ZDLL = (ZPRIM(JLON,JINY-1)-ZPRIM(JLON,JINY-2))
      ZD2RR= ZDRR-ZDR
      ZD2LL= ZDL-ZDLL
      ZC(4)  = (ZD2RR-ZD2R+ZD2L-ZD2LL)/768.
      ZC(5)  = (ZD2RR-3.*ZD2R+3.*ZD2L-ZD2LL)/3848.
    ENDIF
!                Interpolation PFXY coefficients SE corner of cell
    JINYM=0
    ZYM=-1.+2.*(-ZLAT_OUT(JLAT-1)+ZLAT_IN(ILAT_IO(JLAT-1))) &
      &      /ZDLAT_IN(ILAT_IO(JLAT-1)+1)
    ZYM2=ZYM*ZYM
    IF (JINYM/=JINY) THEN
      ZCM(:)=0.
      ZDC  = (ZPRIM(JLON,JINYM+1)-ZPRIM(JLON,JINYM  ))
      ZCM(0) =(ZPRIM(JLON,JINYM+1)+ZPRIM(JLON,JINYM))/2.
      ZCM(1) = ZDC/2.
      IF (KINTORD >= 2) THEN
        ZDR  = (ZPRIM(JLON,JINYM+2)-ZPRIM(JLON,JINYM+1))
        ZDL  = (ZPRIM(JLON,JINYM  )-ZPRIM(JLON,JINYM-1))
        ZD2R = ZDR-ZDC
        ZD2L = ZDC-ZDL
        ZCM(2) = (ZD2R+ZD2L)/16.
        ZCM(3) = (ZD2R-ZD2L)/48.
      ENDIF
      IF (KINTORD >= 3) THEN
        ZDRR = (ZPRIM(JLON,JINYM+3)-ZPRIM(JLON,JINYM+2))
        ZDLL = (ZPRIM(JLON,JINYM-1)-ZPRIM(JLON,JINYM-2))
        ZD2RR= ZDRR-ZDR
        ZD2LL= ZDL-ZDLL
        ZCM(4) = (ZD2RR-ZD2R+ZD2L-ZD2LL)/768.
        ZCM(5) = (ZD2RR-3.*ZD2R+3.*ZD2L-ZD2LL)/3848.
      ENDIF
    ELSE
      ZCM(:)=ZC(:)
    ENDIF 
!                Line integral along E boundary PFX(E)=PFXY(NE)-PFXY(SE)
    ZPRIM(JLON,0)= ( (             ZC(0)+ ZC(1)*ZY      &
                 &    +(ZY2-1.)*(  ZC(2)+ ZC(3)*ZY      &
                 &    +(ZY2-9.)*(  ZC(4)+ ZC(5)*ZY)))   &
                 &  -(            ZCM(0)+ZCM(1)*ZYM     &
                 &    +(ZYM2-1.)*(ZCM(2)+ZCM(3)*ZYM     &
                 &    +(ZYM2-9.)*(ZCM(4)+ZCM(5)*ZYM))) )&
                 &/ZDLAT_OUT(JLAT)
  ENDDO 
!*         2.3 Output field by differencing PF,  PEX(E)-PEX(W)

  DO JLON=1,KLON_OUT(JLAT)
    JNUM=JNUM+1
    PFLD_OUT(JNUM) = (ZPRIM(JLON,0)-ZPRIM(JLON-1,0))&
                   &/(ZHLON_OUT(JLAT)*ZHLAT_OUT(JLAT)*ZDLON_OUT(JLAT))
  ENDDO
ENDDO

IF (ALLOCATED(ZPRIMX)) DEALLOCATE(ZPRIMX)
IF (ALLOCATED(ZPRIM )) DEALLOCATE(ZPRIM )

IF (PRESENT(PDELPOUT)) THEN
  PFLD_OUT(:)=PFLD_OUT(:)/PDELPOUT(:)
ENDIF

IF (LHOOK) CALL DR_HOOK('GRID_BICONSERV',1,ZHOOK_HANDLE)

END SUBROUTINE GRID_BICONSERV

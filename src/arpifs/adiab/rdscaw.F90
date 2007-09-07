!ocl list_copy(32,IADDR)
!ocl list_copy(32,PLSDEPI)
!ocl list_copy(32,PLATI)
!ocl list_copy(32,PIPI0)
!ocl list_copy(32,PIPI1)
!ocl list_copy(32,PIPI2)
SUBROUTINE RDSCAW(KPROMB,KSTART,KPROF,KGLN,KGLX,&
 & KSTABUF,KWIS,KFRSTLOFF,KEXT,K1,K2,K3,K4,&
 & P4JP,PIS2,PLSDEPI,PLATI,&
 & PIPI0,PIPI1,PIPI2,PLON,PLAT,&
 & PDLAT,PCLA,PDLO,KL0,&
 & KARXB1,KMASK2)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPRAD  , ONLY : LRADONDEM,LRADONDEM_ACTIVE

!**** *RDSCAW  -  semi-LAgrangian scheme:
!                 Storage of Coordinates And Weights.

!     Purpose.
!     --------
!       Determines the interpolation grid:
!       - computation of the latitude and the longitude of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - computation of weights.
!       Storage of coordinates and weights.

!**   Interface.
!     ----------
!        *CALL* *RDSCAW( ... )

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMB  - horizontal dimension for interpolation point quantities.
!          KSTART  - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=0,IGL) in the KPROMB arrays.
!          KWIS    - kind of interpolation.
!          KFRSTLOFF   - offset for first lat of own a-set in grid-point space,
!                        see NFRSTLOFF
!          KEXT    - latitude extension mapping array (see NSLEXT)
!          K1,K2,K3,K4 - for dimensioning KEXT
!          KARXB1  - leading dimension of radiation buffer
!          P4JP    - Approximative inverse of the differences of latitudes.
!          PIS2    - PI / 2
!          PLSDEPI - (Number of points by latitude) / (2 * PI) .
!          PLATI   - latitude on the computational sphere.
!          PIPI0   - coefficients for the bicubic interpolations.
!          PIPI1   - coefficients for the bicubic interpolations.
!          PIPI2   - coefficients for the bicubic interpolations.
!          PLON    - Interpolation point longitude on the computational sphere.
!          PLAT    - Interpolation point latitude on the computational sphere.

!        OUTPUT:
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KMASK2  - mask for on-demand comms

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------

!        No external.
!        Called by RADINTG

!     Reference.
!     ----------

!     Author.
!     -------
!        G.Mozdzynski (based on lascaw)

!     Modifications.
!     --------------
!        Original : November 2001
!        Modified 02-10-01 GMozdzynski support on-demand radiation comms
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib 28-Jul-2006 Porting to NEC
!     ------------------------------------------------------------------

IMPLICIT NONE

!     INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: K1 
INTEGER(KIND=JPIM),INTENT(IN)    :: K2 
INTEGER(KIND=JPIM),INTENT(IN)    :: K3 
INTEGER(KIND=JPIM),INTENT(IN)    :: K4 
INTEGER(KIND=JPIM),INTENT(IN)    :: KARXB1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEXT(K1:K2,K3:K4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P4JP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSDEPI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLATI(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI0(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI1(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIPI2(KGLN:KGLX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMB) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMB) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMB) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMB,2:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(KPROMB,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KL0(KPROMB,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KMASK2(KARXB1+4) 
!     OUTPUT:
INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: ILA, ILO, ILO1, ILO2, ILO3, IZLAT, JLAT, JROF

REAL(KIND=JPRB) :: PD, ZDA, ZDB, ZDC, ZDD, ZLO, ZLO1, ZLO2, ZLO3


REAL(KIND=JPRB) :: FHLO1
REAL(KIND=JPRB) :: FHLO2
REAL(KIND=JPRB) :: FHLO3
REAL(KIND=JPRB) :: FHLO4
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!CDIR DUPLICATE(IADDR,32)
!CDIR DUPLICATE(PLSDEPI,32)
!CDIR DUPLICATE(PLATI,32)
!CDIR DUPLICATE(PIPI0,32)
!CDIR DUPLICATE(PIPI1,32)
!CDIR DUPLICATE(PIPI2,32)

!     FUNCTIONS:
FHLO1(PD)= (1.0_JPRB-PD)*(1.0_JPRB-PD)*(1.0_JPRB+2.0_JPRB*PD)
FHLO2(PD)= PD*PD*(3._JPRB-2.0_JPRB*PD)
FHLO3(PD)= PD*(1.0_JPRB-PD)*(1.0_JPRB-PD)
FHLO4(PD)=-PD*PD*(1.0_JPRB-PD)

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF (LHOOK) CALL DR_HOOK('RDSCAW',0,ZHOOK_HANDLE)
DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)
ENDDO
!CDIR DU_UPDATE(IADDR)

!        Coordinates and weights for bilinear interpolations.

IF (KWIS == 201) THEN

!OCL NOVREC
  DO JROF=KSTART,KPROF

    IZLAT =INT(P4JP*(PIS2-PLAT(JROF))+0.75_JPRB)-KFRSTLOFF
    ILA   =IZLAT+NINT(SIGN(0.5_JPRB,PLATI(IZLAT)-PLAT(JROF))-1.5_JPRB)
    PDLAT(JROF)=(PLAT(JROF)-PLATI(ILA+1))&
     & /(PLATI(ILA+2)-PLATI(ILA+1))  

    ZLO1  =PLON(JROF)*PLSDEPI(ILA+1)
    ILO1  =INT(ZLO1)
    PDLO(JROF,1)=ZLO1-REAL(ILO1,JPRB)
    ZLO2  =PLON(JROF)*PLSDEPI(ILA+2)
    ILO2  =INT(ZLO2)
    PDLO(JROF,2)=ZLO2-REAL(ILO2,JPRB)

    KL0(JROF,1)=IADDR(ILA+1)+KEXT(ILO1,ILA+1)
    KL0(JROF,2)=IADDR(ILA+2)+KEXT(ILO2,ILA+2)

    IF( LRADONDEM.AND..NOT.LRADONDEM_ACTIVE )THEN
      KMASK2(KL0(JROF,1))=4
      KMASK2(KL0(JROF,2))=4
    ENDIF

  ENDDO

ENDIF

!        Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

!OCL NOVREC
  DO JROF=KSTART,KPROF

    IZLAT =INT(P4JP*(PIS2-PLAT(JROF))+0.75_JPRB)-KFRSTLOFF
    ILA   =IZLAT+NINT(SIGN(0.5_JPRB,PLATI(IZLAT)-PLAT(JROF))-1.5_JPRB)
    PDLAT(JROF)=(PLAT(JROF)-PLATI(ILA+1))&
     & /(PLATI(ILA+2)-PLATI(ILA+1))  

    ZDA   =PLAT(JROF)-PLATI(ILA)
    ZDB   =PLAT(JROF)-PLATI(ILA+1)
    ZDC   =PLAT(JROF)-PLATI(ILA+2)
    ZDD   =PLAT(JROF)-PLATI(ILA+3)

    PCLA(JROF,2)=ZDA    *ZDC*ZDD*PIPI0(ILA+1)
    PCLA(JROF,3)=ZDA*ZDB    *ZDD*PIPI1(ILA+1)
    PCLA(JROF,4)=ZDA*ZDB*ZDC    *PIPI2(ILA+1)

    ZLO   =PLON(JROF)*PLSDEPI(ILA  )
    ILO   =INT(ZLO )
    PDLO(JROF,0)=ZLO -REAL(ILO ,JPRB)
    ZLO1  =PLON(JROF)*PLSDEPI(ILA+1)
    ILO1  =INT(ZLO1)
    PDLO(JROF,1)=ZLO1-REAL(ILO1,JPRB)
    ZLO2  =PLON(JROF)*PLSDEPI(ILA+2)
    ILO2  =INT(ZLO2)
    PDLO(JROF,2)=ZLO2-REAL(ILO2,JPRB)
    ZLO3  =PLON(JROF)*PLSDEPI(ILA+3)
    ILO3  =INT(ZLO3)
    PDLO(JROF,3)=ZLO3-REAL(ILO3,JPRB)

    KL0(JROF,0)=IADDR(ILA  )+KEXT(ILO ,ILA  )
    KL0(JROF,1)=IADDR(ILA+1)+KEXT(ILO1,ILA+1)
    KL0(JROF,2)=IADDR(ILA+2)+KEXT(ILO2,ILA+2)
    KL0(JROF,3)=IADDR(ILA+3)+KEXT(ILO3,ILA+3)

    IF( LRADONDEM.AND..NOT.LRADONDEM_ACTIVE )THEN
      KMASK2(KL0(JROF,0))=4
      KMASK2(KL0(JROF,1))=4
      KMASK2(KL0(JROF,2))=4
      KMASK2(KL0(JROF,3))=4
    ENDIF

  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK('RDSCAW',1,ZHOOK_HANDLE)
END SUBROUTINE RDSCAW

!ocl list_copy(32,IADDR)
!ocl list_copy(32,PLSDEPI)
!ocl list_copy(32,PLATI)
!ocl list_copy(32,PIPI0)
!ocl list_copy(32,PIPI1)
!ocl list_copy(32,PIPI2)
SUBROUTINE RDSCAW(KPROMB,KSTART,KPROF,KGLN,KGLX &
                 &,KSTABUF,KWIS,KFRSTLOFF,KEXT,K1,K2,K3,K4 &
                 &,P4JP,PIS2,PLSDEPI,PLATI &
                 &,PIPI0,PIPI1,PIPI2,PLON,PLAT &
                 &,PDLAT,PCLA,PDLO,KL0 &
                 &,KARXB1,KMASK2)


#include "tsmbkind.h"

USE YOMPRAD  , ONLY : LRADONDEM,LRADONDEM_ACTIVE


#ifdef DOC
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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) ::  KPROMB
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KGLN
INTEGER_M,INTENT(IN) ::  KGLX
INTEGER_M,INTENT(IN) ::  KSTABUF(KGLN:KGLX)
INTEGER_M,INTENT(IN) ::  KWIS
INTEGER_M,INTENT(IN) ::  KFRSTLOFF
INTEGER_M,INTENT(IN) ::  KEXT(K1:K2,K3:K4)
INTEGER_M,INTENT(IN) ::  K1,K2,K3,K4
INTEGER_M,INTENT(IN) ::  KARXB1
REAL_B,INTENT(IN) ::  P4JP
REAL_B,INTENT(IN) ::  PIS2
REAL_B,INTENT(IN) ::  PLSDEPI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PLATI(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI0(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI1(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PIPI2(KGLN:KGLX)
REAL_B,INTENT(IN) ::  PLON(KPROMB)
REAL_B,INTENT(IN) ::  PLAT(KPROMB)

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PDLAT(KPROMB)
REAL_B,INTENT(OUT) ::  PCLA (KPROMB,2:4)
REAL_B,INTENT(OUT) ::  PDLO (KPROMB,0:3)
INTEGER_M,INTENT(OUT) ::  KL0 (KPROMB,0:3)
INTEGER_M,INTENT(OUT) ::  KMASK2(KARXB1+4)

!     LOCAL INTEGER ARRAYS:
INTEGER_M :: IADDR(KGLN:KGLX)

!     LOCAL INTEGER SCALARS:
INTEGER_M :: ILA, ILO, ILO1, ILO2, ILO3, IZLAT, JLAT, JROF

!     LOCAL REAL SCALARS:
REAL_B :: PD, ZDA, ZDB, ZDC, ZDD, ZLO, ZLO1, ZLO2, ZLO3

!     LOCAL LOGICAL SCALARS:

!     LOCAL REAL FUNCTIONS:
REAL_B :: FHLO1
REAL_B :: FHLO2
REAL_B :: FHLO3
REAL_B :: FHLO4

!     FUNCTIONS:
FHLO1(PD)= (_ONE_-PD)*(_ONE_-PD)*(_ONE_+_TWO_*PD)
FHLO2(PD)= PD*PD*(3._JPRB-_TWO_*PD)
FHLO3(PD)= PD*(_ONE_-PD)*(_ONE_-PD)
FHLO4(PD)=-PD*PD*(_ONE_-PD)

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------



DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)
ENDDO


!        Coordinates and weights for bilinear interpolations.

IF (KWIS == 201) THEN

!OCL NOVREC
  DO JROF=KSTART,KPROF

    IZLAT =INT(P4JP*(PIS2-PLAT(JROF))+0.75_JPRB)-KFRSTLOFF
    ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF))-1.5_JPRB)
    PDLAT(JROF)=(PLAT(JROF)-PLATI(ILA+1))&
     &/(PLATI(ILA+2)-PLATI(ILA+1))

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
    ILA   =IZLAT+NINT(SIGN(_HALF_,PLATI(IZLAT)-PLAT(JROF))-1.5_JPRB)
    PDLAT(JROF)=(PLAT(JROF)-PLATI(ILA+1))&
     &/(PLATI(ILA+2)-PLATI(ILA+1))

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

RETURN
END SUBROUTINE RDSCAW

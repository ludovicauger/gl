!ocl list_copy(32,IADDR)
!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVETAH)
!ocl list_copy(32,PVCUICO)
SUBROUTINE ELASCAW(&
 ! --- INPUT -------------------------------------------------
 & KPROMA,KPROMB,KSTART,KPROF,KSLEV,KFLEV,KGLN,KGLX,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR,KHVI,&
 & PLON,PLAT,PLEV,&
 & PVETAF,PVETAH,KVAUT,&
 & PVCUICO,KRLEVX,PVRLEVX,&
 ! --- OUTPUT ------------------------------------------------
 & PDLAT,PCLA,PDLO,KL0,KLH0,KLEV,PDVER,PVINTW,PVINTWS,PVINTDS,&
 & PVDERW,PHVW,KDEP,&
 ! --- INPUT-TEST --------------------------------------------
 & CDLOCK)  

!**** *ELASCAW  -  semi-Lagrangian scheme:
!                 Storage of Coordinates And Weights.
!                 ALADIN version

!     Purpose.
!     --------
!       Determines the interpolation grid:
!       - computation of the coordinates of the
!         point situated at the upper left corner of the 16 points
!         square, and of the interpolation point.
!       - computation of weights.
!       Storage of coordinates and weights.
!       This routine can be used for both layer and interlayer data
!       for parts 1.01, 1.02, 1.03, 2.01, 2.02.
!       Part 1.04 is currently valid for layer data only.

!**   Interface.
!     ----------
!        *CALL* *ELASCAW( ... )

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point quantities.
!          KSTART  - first element of arrays where computations are performed.
!          KPROF   - depth of work.
!          KSLEV   - start vertical dimension (0 or 1).
!                    if zero, the routine is used for interlayer data.
!                    if one, the routine is used for layer data.
!          KFLEV   - vertical dimension.
!          KGLN    - lower dimension for latitude.
!          KGLX    - upper dimension for latitude.
!          KDLUN   - the right edge of C+I zone of LAM area
!          KDLUX   - the left  edge of C+I zone of LAM area
!          KDGUN   - the bottom edge of C+I zone of LAM area
!          KDGUX   - the upper  edge of C+I zone of LAM area
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KSTABUF - for a latitude IGL, KSTABUF(IGL) is the
!                    address of the element corresponding to
!                    (ILON=1,IGL) in the KPROMB arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KWIS    - kind of interpolation.
!          KHOR    - 0: Horizontal interpolation for each level
!                       of a 3D variable.
!                    1: Interpolation for all origin points corresponding
!                       to a final point of a 2D variable.
!          KHVI    - 1/0: filling weights arrays PVDERW and PHVW is
!                    necessary/not necessary.
!          PLON    - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUNG;NDLON>)
!          PLAT    - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSAG;NDGENG>)
!          PLEV    - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels
!          PVETAH  - Values of ETA at half levels.
!          KVAUT   - Help table for vertical box search: gives the number
!                    of the layer or interlayer immediately above eta.
!          PVCUICO - Denominators of the vertical cubic interpolation coef.
!          KRLEVX  - Dimension of KVAUT.
!          PVRLEVX - REAL(KRLEVX).

!        OUTPUT:
!          PDLAT   - weight (distance) for horizontal interpolation
!                    on a same latitude.
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal interpolation
!                    on a same longitude.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          KLH0    - second value of index of the four western points
!                    of the 16 points interpolation grid if needed.
!                    Hermite interpolations or 12 points interpolations.
!          KLEV    - lower level of the vertical interpolation
!                    grid needed for vertical interpolations.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights
!          PVINTWS - Vertical spline interpolation weights
!          PVINTDS - Vertical interpolation distances for spline.
!          PVDERW  - weights to compute vertical derivatives necessary for
!                    Hermite cubic vertical interpolation.
!          PHVW    - Hermite vertical cubic interpolation weights.
!          KDEP    - indication of the interpolation stencil latitudial
!                    dependences (used for LVECADIN=.T. option in adjoint)

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments. 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINA and LARCINHA.

!     Reference.
!     ----------

!     Author.
!     -------
!        M. JANOUSEK, after the subroutine LASCAW written by K. YESSAD
!        METEO-FRANCE, CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : MARCH 1994.
!        Modifications: 17.01. 1995: by Radmila: phasing with cy13
!                                                optimization of calcul
!                       22.11.96 M. EL ABED phasing with cy15t4
!        Modified 10-11-00 by I. GOSPODINOV: phasing with cy23
!        Modified 01-03-16 by M. Janousek: adaptation to on-demand s-L comm.
!        Modified 02-03-21 by A. Bogatchev:pruning kwis=204,205, clean variables
!                          kvautn, ilevm1, ilevp1, following LASCAW
!        Modified 02-03-21 by K. YESSAD: adapt to LASCAW (including pruning)
!        01-09-05 : C. Fischer - debug mask computation for on-demand SL/screening
!        R. El Khatib : 01-12-06 Cleaning sm variables
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!         => adapt to use this routine for both interlayer and layer data.
!        Modified 04-2003 : O.Spaniel phasing CY26
!        Modified 19-09-2003 : A. Bogatchev phasing to CY26_r4
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified 04-10-07 : A.Trojakova phasing CY29
!        Modified 04-10-17 : A.Bogatchev  bug-fix
!        Modified 09-11-2004 F. Vana : - vertical distances for 4p-spline,
!                                      - optimalization for NEC
!        Modified 28-07-2006 R. El Khatib + NEC support team : optimization
!        for vector platforms (translation of VPP list_copy directives)
!        F.Vana   08-Jan-2007 KDEP for vectorized SL adjoint
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF
USE YOMMASK  , ONLY : MASK_SL2, LSLONDEM_ACTIVE, MASK_SL2A, LNEW_MASK_SL
USE YOMCVER  , ONLY : RFAA ,RFBB ,RFCC ,RFDD
USE YOMLUN   , ONLY : NULOUT

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGLX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLEVX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM)               :: KDGUN ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM)               :: KFLDX ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTABUF(KGLN:KGLX) 
INTEGER(KIND=JPIM)               :: KBUFP(KGLN:KGLX) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KWIS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KHOR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLEV(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAF(0:KFLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVETAH(0:KFLEV) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVAUT(0:KRLEVX) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCUICO(4,0:KFLEV-KSLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVRLEVX 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLA(KPROMB,KSLEV:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDLO(KPROMB,KSLEV:KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0(KPROMB,KSLEV:KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLH0(KPROMB,KSLEV:KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLEV(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDVER(KPROMB,KSLEV:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTW(KPROMB,KSLEV:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTWS(KPROMB,KSLEV:KFLEV,1:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVINTDS(KPROMB,KSLEV:KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVDERW(KPROMB,KSLEV:KFLEV,2*KHVI,2*KHVI) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PHVW(KPROMB,KSLEV:KFLEV,4*KHVI) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KDEP(KPROMB,KSLEV:KFLEV) 
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
!     ----------------------------------------------------------------

INTEGER(KIND=JPIM) :: IADDR(KGLN:KGLX)

INTEGER(KIND=JPIM) :: IDIF, IDLUN1, IDLUX1, IFLVM2, ILA, ILA1, ILA2, ILA3,&
 & ILAG, ILEV, ILEVV, ILO, JLAT, JLEV, JROF  

REAL(KIND=JPRB) :: PD, ZD1, ZD2, ZD3, ZD4, ZDA, ZDB, ZDC, ZDD,&
 & ZDEN1, ZDEN2, ZDVER, ZFAC, ZNUM  

REAL(KIND=JPRB) :: ZVETA(0:KFLEV+KSLEV)

REAL(KIND=JPRB) :: FHLO1
REAL(KIND=JPRB) :: FHLO2
REAL(KIND=JPRB) :: FHLO3
REAL(KIND=JPRB) :: FHLO4
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM), PARAMETER :: JPDUP = 33
INTEGER(KIND=JPIM) :: J_, JK_
INTEGER(KIND=JPIM) :: IADDR_  (JPDUP,KGLN:KGLX)
REAL(KIND=JPRB)    :: ZVETAF_ (JPDUP,0:KFLEV+1) 
REAL(KIND=JPRB)    :: ZVETAH_ (JPDUP,0:KFLEV) 
REAL(KIND=JPRB)    :: ZVCUICO_(JPDUP,4,0:KFLEV-KSLEV) 

! * FUNCTIONS:
FHLO1(PD)= (1.0_JPRB-PD)*(1.0_JPRB-PD)*(1.0_JPRB+2.0_JPRB*PD)
FHLO2(PD)= PD*PD*(3._JPRB-2.0_JPRB*PD)
FHLO3(PD)= PD*(1.0_JPRB-PD)*(1.0_JPRB-PD)
FHLO4(PD)=-PD*PD*(1.0_JPRB-PD)

!     ----------------------------------------------------------------

#include "abor1.intfb.h"

!     ----------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('ELASCAW',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'ELASCAW') CALL ABOR1('ELASCAW: BAD NUMBER OF ARGUMENTS!')

!     ----------------------------------------------------------------

!*       0.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

DO JLAT=KGLN,KGLX
  IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)+KPROMA*(1-KSLEV)
ENDDO

DO J_ = 1, JPDUP 
DO JK_ = KGLN, KGLX
  IADDR_(J_,JK_)=IADDR(JK_)
ENDDO
ENDDO
DO J_ = 1, JPDUP 
  ZVETAF_ (J_,  0:KFLEV+1)=PVETAF (0:KFLEV+1)
  ZVETAH_ (J_,  0:KFLEV)  =PVETAH (0:KFLEV)
  ZVCUICO_(J_,1,0:KFLEV-KSLEV)=PVCUICO(1,0:KFLEV-KSLEV)
  ZVCUICO_(J_,2,0:KFLEV-KSLEV)=PVCUICO(2,0:KFLEV-KSLEV)
  ZVCUICO_(J_,3,0:KFLEV-KSLEV)=PVCUICO(3,0:KFLEV-KSLEV)
  ZVCUICO_(J_,4,0:KFLEV-KSLEV)=PVCUICO(4,0:KFLEV-KSLEV)
ENDDO

IFLVM2=KFLEV-2

IF (KSLEV==1) ZVETA(0:KFLEV+KSLEV)=PVETAF(0:KFLEV+KSLEV)
IF (KSLEV==0) ZVETA(0:KFLEV+KSLEV)=PVETAH(0:KFLEV+KSLEV)
IF (KSLEV==0) THEN
  IDIF=KPROMA
ELSE
  IDIF=0
ENDIF

!     ----------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

IDLUN1=KDLUN-1
IDLUX1=KDLUX-1

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
!OCL NOVREC
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,1)
      PDLO(JROF,JLEV,0)=PDLO(JROF,JLEV,1)

      ILEV  =KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEV+2)) > 0.0_JPRB) ILEV=ILEV+1  

      KLEV(JROF,JLEV)=ILEV

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEV+1))/&
       & (ZVETA(ILEV+2)-ZVETA(ILEV+1))  

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KDEP(JROF,JLEV)= (ILA1 -ILA2 +1)*7

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        1.02  Coordinates and weights for trilinear interpolations
!              + 4 points interpolations.

IF (KWIS == 102) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!OCL NOVREC
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

      ILEVV =KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KDEP(JROF,JLEV)= (ILA1 -ILA2 +1)*7 

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(KL0(JROF,JLEV,1)-IDIF)=2
          MASK_SL2A(KL0(JROF,JLEV,2)-IDIF)=2
        ELSE
          MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        ENDIF
      ENDIF

      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV

      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).

IF (KWIS == 103) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

!OCL NOVREC
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ZDA=PLAT(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-1.0_JPRB
      ZDC=ZDA-2.0_JPRB
      ZDD=ZDA-3._JPRB
      PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.0_JPRB
      PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.0_JPRB
      PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)
      KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
       &              + (ILA2 -ILA3 +1)*4

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        IF(LNEW_MASK_SL)THEN
          MASK_SL2A(KL0(JROF,JLEV,0)-IDIF)=2
          MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
          MASK_SL2A(KL0(JROF,JLEV,3)-IDIF)=2
        ELSE
          MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
          MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
        ENDIF
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

    ENDDO

    DO JROF=KSTART,KPROF
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= KSLEV.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV(JROF,JLEV)-ZVETA(ILEVV  )
        ZD2=PLEV(JROF,JLEV)-ZVETA(ILEVV+1)
        ZD3=PLEV(JROF,JLEV)-ZVETA(ILEVV+2)
        ZD4=PLEV(JROF,JLEV)-ZVETA(ILEVV+3)
        J_ = MOD(JROF+1-KSTART,JPDUP)+1
        PVINTW(JROF,JLEV,2)=ZD1    *ZD3*ZD4*ZVCUICO_(J_,2,ILEVV)
        PVINTW(JROF,JLEV,3)=ZD1*ZD2    *ZD4*ZVCUICO_(J_,3,ILEVV)
        PVINTW(JROF,JLEV,4)=ZD1*ZD2*ZD3    *ZVCUICO_(J_,4,ILEVV)
        PVINTDS(JROF,JLEV,2)=ZVETA(ILEVV+1)-ZVETA(ILEVV  )
        PVINTDS(JROF,JLEV,3)=ZVETA(ILEVV+2)-ZVETA(ILEVV+1)
        PVINTDS(JROF,JLEV,4)=ZVETA(ILEVV+3)-ZVETA(ILEVV+2)
      ELSE
        PVINTW(JROF,JLEV,2)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=0.0_JPRB
        PVINTDS(JROF,JLEV,2)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTDS(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTDS(JROF,JLEV,4)=0.0_JPRB
      ENDIF
    ENDDO
  ENDDO

ENDIF

!        1.04  Coordinates and weights for ( horizontal 12 points
!              + vertical Hermite cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.

IF (KWIS == 104) THEN

  ! * !!! case KWIS=104 valid only for KSLEV=1 !!!

  IF (KSLEV == 0) THEN
    WRITE(NULOUT,*) ' ELASCAW: OPTION KWIS=104 IS NOT YET CODED'
    WRITE(NULOUT,*) ' FOR INTERPOLATIONS ON HALF-LAYER DATA.'
    CALL ABOR1(' ELASCAW: ABOR1')
  ENDIF

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

!OCL NOVREC
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ZDA=PLAT(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-1.0_JPRB
      ZDC=ZDA-2.0_JPRB
      ZDD=ZDA-3._JPRB
      PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.0_JPRB
      PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.0_JPRB
      PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+1))/&
       & (ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1))  
      ZDVER=PDVER(JROF,JLEV)
      PHVW(JROF,JLEV,1)=FHLO1(ZDVER)
      PHVW(JROF,JLEV,2)=FHLO2(ZDVER)
      PHVW(JROF,JLEV,3)=FHLO3(ZDVER)
      PHVW(JROF,JLEV,4)=FHLO4(ZDVER)

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)
      ! Not yet coded for TL/AD
      !KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
      ! &              + (ILA2 -ILA3 +1)*4

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

    ENDDO

    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV  )
        ZD2=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+1)
        ZD3=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+2)
        ZD4=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+3)
        PVINTW(JROF,JLEV,2)=ZD1    *ZD3*ZD4*ZVCUICO_(J_,2,ILEVV)
        PVINTW(JROF,JLEV,3)=ZD1*ZD2    *ZD4*ZVCUICO_(J_,3,ILEVV)
        PVINTW(JROF,JLEV,4)=ZD1*ZD2*ZD3    *ZVCUICO_(J_,4,ILEVV)
        PVINTDS(JROF,JLEV,2)=ZVETAF_(J_,ILEVV+1)-ZVETAF_(J_,ILEVV  )
        PVINTDS(JROF,JLEV,3)=ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1)
        PVINTDS(JROF,JLEV,4)=ZVETAF_(J_,ILEVV+3)-ZVETAF_(J_,ILEVV+2)
        ZNUM=ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1)
        ZDEN1=ZVETAH_(J_,ILEVV+1)-ZVETAH_(J_,ILEVV)
        ZDEN2=ZVETAH_(J_,ILEVV+2)-ZVETAH_(J_,ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=0.5_JPRB*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,2,1)=0.5_JPRB*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=0.5_JPRB*ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=0.5_JPRB*ZNUM/ZDEN2

      ELSEIF (ILEVV == 0) THEN
        PVINTW(JROF,JLEV,2)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=0.0_JPRB
        PVINTDS(JROF,JLEV,2)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTDS(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTDS(JROF,JLEV,4)=0.0_JPRB
        ZNUM=ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1)
        ZDEN1=ZVETAH_(J_,ILEVV+1)-ZVETAH_(J_,ILEVV)
        ZDEN2=ZVETAH_(J_,ILEVV+2)-ZVETAH_(J_,ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=0.0_JPRB
        PVDERW(JROF,JLEV,2,1)=ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=0.5_JPRB*ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=0.5_JPRB*ZNUM/ZDEN2
      ELSEIF (ILEVV == KFLEV-2) THEN
        PVINTW(JROF,JLEV,2)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=0.0_JPRB
        PVINTDS(JROF,JLEV,2)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTDS(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTDS(JROF,JLEV,4)=0.0_JPRB
        ZNUM=ZVETAF_(J_,ILEVV+2)-ZVETAF_(J_,ILEVV+1)
        ZDEN1=ZVETAH_(J_,ILEVV+1)-ZVETAH_(J_,ILEVV)
        ZDEN2=ZVETAH_(J_,ILEVV+2)-ZVETAH_(J_,ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=0.5_JPRB*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,2,1)=0.5_JPRB*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=0.0_JPRB

      ENDIF
    ENDDO
  ENDDO
ENDIF

!        1.05  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations )
!              with vertical Hermite cubic interpolations.
!              For vertical interpolation cubic B-spline
!              interpolation are used.  

IF (KWIS == 105) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN

!OCL NOVREC
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ZDA=PLAT(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-1.0_JPRB
      ZDC=ZDA-2.0_JPRB
      ZDD=ZDA-3._JPRB
      PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.0_JPRB
      PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.0_JPRB
      PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEVV=KVAUT(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       & (PLEV(JROF,JLEV)-ZVETA(ILEVV+2)) > 0.0_JPRB) ILEVV=ILEVV+1  

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-ZVETA(ILEVV+1))/&
       & (ZVETA(ILEVV+2)-ZVETA(ILEVV+1))  

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)
      ! Not yet coded for TL/AD
      !KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
      ! &              + (ILA2 -ILA3 +1)*4

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

    ENDDO

    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1
      ILEVV=KLEV(JROF,JLEV)
! weights for cubic Lagrange interpolation
      IF(ILEVV >= KSLEV.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV(JROF,JLEV)-ZVETA(ILEVV  )
        ZD2=PLEV(JROF,JLEV)-ZVETA(ILEVV+1)
        ZD3=PLEV(JROF,JLEV)-ZVETA(ILEVV+2)
        ZD4=PLEV(JROF,JLEV)-ZVETA(ILEVV+3)
        PVINTW(JROF,JLEV,2)=ZD1    *ZD3*ZD4*ZVCUICO_(J_,2,ILEVV)
        PVINTW(JROF,JLEV,3)=ZD1*ZD2    *ZD4*ZVCUICO_(J_,3,ILEVV)
        PVINTW(JROF,JLEV,4)=ZD1*ZD2*ZD3    *ZVCUICO_(J_,4,ILEVV)
        PVINTDS(JROF,JLEV,2)=ZVETA(ILEVV+1)-ZVETA(ILEVV  )
        PVINTDS(JROF,JLEV,3)=ZVETA(ILEVV+2)-ZVETA(ILEVV+1)
        PVINTDS(JROF,JLEV,4)=ZVETA(ILEVV+3)-ZVETA(ILEVV+2)
      ELSE
        PVINTW(JROF,JLEV,2)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=0.0_JPRB
        PVINTDS(JROF,JLEV,2)=1.0_JPRB-PDVER(JROF,JLEV)
        PVINTDS(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTDS(JROF,JLEV,4)=0.0_JPRB
      ENDIF

! weights for cubic spline interpolation

      ZD2=PLEV(JROF,JLEV)-ZVETAF_(J_,ILEVV+1)

      PVINTWS(JROF,JLEV,1)=RFAA(4,ILEVV  )+ZD2*( RFBB(4,ILEVV  ) + &
       & ZD2*(RFCC(4,ILEVV   ) + ZD2*RFDD(4,ILEVV  ) ) )  
      PVINTWS(JROF,JLEV,2)=RFAA(3,ILEVV+1)+ZD2*( RFBB(3,ILEVV+1) + &
       & ZD2*( RFCC(3,ILEVV+1) + ZD2*RFDD(3,ILEVV+1) ) )  
      PVINTWS(JROF,JLEV,3)=RFAA(2,ILEVV+2)+ZD2*( RFBB(2,ILEVV+2) + &
       & ZD2*( RFCC(2,ILEVV+2) + ZD2*RFDD(2,ILEVV+2) ) )  
      PVINTWS(JROF,JLEV,4)=RFAA(1,ILEVV+3)+ZD2*( RFBB(1,ILEVV+3) + &
       & ZD2*( RFCC(1,ILEVV+3) + ZD2*RFDD(1,ILEVV+3) ) )  
    ENDDO
  ENDDO

ENDIF

!     ----------------------------------------------------------------

!*       2.    2D MODEL AND CASES IN THE 3D MODEL WHERE ONLY
!              2D INTERPOLATIONS ARE NEEDED.
!              ---------------------------------------------

!        2.01  Coordinates and weights for bilinear interpolations.

IF (KWIS == 201) THEN

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!OCL NOVREC
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KDEP(JROF,JLEV)= (ILA1 -ILA2 +1)*7 

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
      ENDIF

    ENDDO
  ENDDO

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  DO JLEV=KSLEV,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
!OCL NOVREC
    DO JROF=KSTART,KPROF
      J_ = MOD(JROF+1-KSTART,JPDUP)+1

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ZDA=PLAT(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-1.0_JPRB
      ZDC=ZDA-2.0_JPRB
      ZDD=ZDA-3._JPRB
      PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/2.0_JPRB
      PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/2.0_JPRB
      PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB

      ILO =INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR_(J_,ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR_(J_,ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR_(J_,ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR_(J_,ILA3)+NSLEXT(ILO,ILA3)
      KDEP(JROF,JLEV)=(ILA  -ILA1 +1) + (ILA1 -ILA2 +1)*2 &
       &              + (ILA2 -ILA3 +1)*4

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEV

      IF(NPROC > 1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,1)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,2)-IDIF)=4
        MASK_SL2(KL0(JROF,JLEV,3)-IDIF)=4
      ENDIF

    ENDDO
  ENDDO

ENDIF

!     ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELASCAW',1,ZHOOK_HANDLE)
END SUBROUTINE ELASCAW

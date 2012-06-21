!ocl list_copy(32,IADDR)
!ocl list_copy(32,PVETAF)
!ocl list_copy(32,PVETAH)
!ocl list_copy(32,PVCUICO)
SUBROUTINE ELASCAW(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX &
                  &,KDLUN,KDLUX,KDGUN,KDGUX &
                  &,KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR,KHVI &
                  &,PLON,PLAT,PLEV &
                  &,PVETAF,PVETAH,KVAUTF,KVAUTN &
                  &,PVCUICO,KRLEVX,PVRLEVX &
                  &,PDLAT,PCLA,PDLO,KL0,KLH0,KLEV,PDVER,PVINTW &
                  &,PVDERW,PHVW)


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPROC
USE YOMMP    , ONLY : NSLEXT   ,NFRSTLOFF
USE YOMMASK  , ONLY : MASK_SL2, LSLONDEM_ACTIVE

#ifdef DOC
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

!**   Interface.
!     ----------
!        *CALL* *ELASCAW(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KGLN,KGLX
!                       ,KDLUN,KDLUX,KDGUN,KDGUX
!                       ,KFLDN,KFLDX,KSTABUF,KBUFP,KWIS,KHOR
!                       ,PLON,PLAT,PLEV
!                       ,PVETAF,KVAUTF,KVAUTN,PVCUICO,KRLEVX,PVRLEVX
!                       ,PDLAT,PCLA,PDLO,KL0,KLH0,KLEV,PDVER,PVINTW
!                       )

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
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
!                    (ILON=0,IGL) in the KPROMB arrays.
!          KBUFP   - position of the latitudes in the buffer.
!          KWIS    - kind of interpolation.
!          KHOR    - 0: Horizontal interpolation for each level
!                       of a 3D variable.
!                    1: Interpolation for all origin points corresponding
!                       to a final point of a 2D variable.
!          PLON    - x-coordinate of the interpolation point
!                    (in the fractional system <NDLUN;NDLON>)
!          PLAT    - y-coordinate of the interpolation point
!                    (in the fractional system <NDGSA;NDGEN>)
!          PLEV    - vertical coordinate of the interpolation point.
!          PVETAF  - Values of ETA at full levels
!          KVAUTF  - Help table for vertical box search: gives the number
!                    of the layer immediately above eta.
!          KVAUTN  - Help table for vertical box search: gives the number
!                    of the closest layer.
!          PVCUICO - Denominators of the vertical cubic interpolation
!                    coefficients
!          KRLEVX  - Dimension of KVAUTF and KVAUTN.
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
!                    grid needed for vertical interpolations (LAIVRE).
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PVINTW  - Vertical cubic interpolation weights

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCIN.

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDGUN
INTEGER_M :: KDGUX
INTEGER_M :: KDLUN
INTEGER_M :: KDLUX
INTEGER_M :: KFLDN
INTEGER_M :: KFLDX
INTEGER_M :: KFLEV
INTEGER_M :: KGLN
INTEGER_M :: KGLX
INTEGER_M :: KHOR
INTEGER_M :: KHVI
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KPROMB
INTEGER_M :: KRLEVX
INTEGER_M :: KSTART
INTEGER_M :: KWIS

!     DUMMY REAL SCALARS
REAL_B :: PVRLEVX



!     INPUT:
INTEGER_M :: KSTABUF(KGLN:KGLX)
INTEGER_M :: KBUFP(KGLN:KGLX)
REAL_B :: PLON(KPROMB,KFLEV)
REAL_B :: PLAT(KPROMB,KFLEV)
REAL_B :: PLEV(KPROMB,KFLEV)
REAL_B :: PVETAF(0:KFLEV+1)
REAL_B :: PVETAH(0:KFLEV)
INTEGER_M :: KVAUTF(0:KRLEVX)
INTEGER_M :: KVAUTN(0:KRLEVX)
REAL_B :: PVCUICO(4,0:KFLEV-1)
!     OUTPUT:
REAL_B :: PDLAT(KPROMB,KFLEV)
REAL_B :: PCLA (KPROMB,KFLEV,2:4)
REAL_B :: PDLO (KPROMB,KFLEV,0:3)
INTEGER_M :: KL0 (KPROMB,KFLEV,0:3)
INTEGER_M :: KLH0(KPROMB,KFLEV,0:3)
INTEGER_M :: KLEV(KPROMB,KFLEV)
REAL_B :: PDVER(KPROMB,KFLEV)
REAL_B :: PVINTW(KPROMB,KFLEV,2:4)
REAL_B :: PVDERW(KPROMB,KFLEV,2*KHVI,2*KHVI)
REAL_B :: PHVW(KPROMB,KFLEV,4*KHVI)

!     LOCAL:
INTEGER_M :: IADDR(KGLN:KGLX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDLUN1, IDLUX1, IFLVM2, ILA, ILA1, ILA2,&
             &ILA3, ILAG, ILEV, ILEVM1, ILEVP1, ILEVV, &
             &ILO, JLAT, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: PD, ZD1, ZD2, ZD3, ZD4, ZDA, ZDB, ZDC, ZDD,&
          &ZDEN1, ZDEN2, ZDVER, ZFAC, ZNUM

!     LOCAL REAL FUNCTIONS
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
  IADDR(JLAT)=KSTABUF(JLAT)+KPROMA*(0-KFLDN)
ENDDO

IFLVM2=KFLEV-2

!     ----------------------------------------------------------------

!*       1.    3D MODEL.
!              ---------

IDLUN1=KDLUN-1
IDLUX1=KDLUX-1

!        1.01  Coordinates and weights for trilinear interpolations.

IF (KWIS == 101) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

      ILEV  =KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEV < IFLVM2.AND.&
       &(PLEV(JROF,JLEV)-PVETAF(ILEV+2)) > _ZERO_) ILEV=ILEV+1

      KLEV(JROF,JLEV)=ILEV

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEV+1))/&
       &(PVETAF(ILEV+2)-PVETAF(ILEV+1))

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)

      IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
      ENDIF

      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        1.02  Coordinates and weights for trilinear interpolations
!              + 4 points interpolations.

IF (KWIS == 102) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,1)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,1)

      ILEVV =KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       &(PLEV(JROF,JLEV)-PVETAF(ILEVV+2)) > _ZERO_) ILEVV=ILEVV+1

      KLEV(JROF,JLEV)=ILEVV

      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/&
       &(PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)

      IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
      ENDIF

      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV

      KLH0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV

    ENDDO
  ENDDO


ENDIF

!        1.03  Coordinates and weights for ( horizontal 12 points
!              + vertical cubic + 32 points interpolations ) or
!              ( horizontal 12 points + 32 points interpolations ).

IF (KWIS == 103) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ZDA=PLAT(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-_ONE_
      ZDC=ZDA-_TWO_
      ZDD=ZDA-3._JPRB
      PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/_TWO_
      PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/_TWO_
      PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEVV=KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       &(PLEV(JROF,JLEV)-PVETAF(ILEVV+2)) > _ZERO_) ILEVV=ILEVV+1

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/&
       &(PVETAF(ILEVV+2)-PVETAF(ILEVV+1))

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)

      IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0))=4
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
        MASK_SL2(KL0(JROF,JLEV,3))=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

    ENDDO

    DO JROF=KSTART,KPROF
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV(JROF,JLEV)-PVETAF(ILEVV  )
        ZD2=PLEV(JROF,JLEV)-PVETAF(ILEVV+1)
        ZD3=PLEV(JROF,JLEV)-PVETAF(ILEVV+2)
        ZD4=PLEV(JROF,JLEV)-PVETAF(ILEVV+3)
        PVINTW(JROF,JLEV,2)=ZD1    *ZD3*ZD4*PVCUICO(2,ILEVV)
        PVINTW(JROF,JLEV,3)=ZD1*ZD2    *ZD4*PVCUICO(3,ILEVV)
        PVINTW(JROF,JLEV,4)=ZD1*ZD2*ZD3    *PVCUICO(4,ILEVV)
      ELSE
        PVINTW(JROF,JLEV,2)=_ONE_-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=_ZERO_
      ENDIF
    ENDDO
  ENDDO

ENDIF

IF (KWIS == 104) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF
      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ZDA=PLAT(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-_ONE_
      ZDC=ZDA-_TWO_
      ZDD=ZDA-3._JPRB
      PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/_TWO_
      PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/_TWO_
      PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB

      ILO=INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEVV=KVAUTF(INT(PLEV(JROF,JLEV)*ZFAC))-1
      IF(ILEVV < IFLVM2.AND.&
       &(PLEV(JROF,JLEV)-PVETAF(ILEVV+2)) > _ZERO_) ILEVV=ILEVV+1

      KLEV(JROF,JLEV)=ILEVV
      PDVER(JROF,JLEV)=(PLEV(JROF,JLEV)-PVETAF(ILEVV+1))/&
       &(PVETAF(ILEVV+2)-PVETAF(ILEVV+1))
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
      KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)

      IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0))=4
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
        MASK_SL2(KL0(JROF,JLEV,3))=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

      KLH0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)+KPROMA*ILEV
      KLH0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)+KPROMA*ILEV
      KLH0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)+KPROMA*ILEV
      KLH0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)+KPROMA*ILEV

    ENDDO

    DO JROF=KSTART,KPROF
      ILEVV=KLEV(JROF,JLEV)
      IF(ILEVV >= 1.AND.ILEVV <= KFLEV-3) THEN
        ZD1=PLEV(JROF,JLEV)-PVETAF(ILEVV  )
        ZD2=PLEV(JROF,JLEV)-PVETAF(ILEVV+1)
        ZD3=PLEV(JROF,JLEV)-PVETAF(ILEVV+2)
        ZD4=PLEV(JROF,JLEV)-PVETAF(ILEVV+3)
        PVINTW(JROF,JLEV,2)=ZD1    *ZD3*ZD4*PVCUICO(2,ILEVV)
        PVINTW(JROF,JLEV,3)=ZD1*ZD2    *ZD4*PVCUICO(3,ILEVV)
        PVINTW(JROF,JLEV,4)=ZD1*ZD2*ZD3    *PVCUICO(4,ILEVV)
        ZNUM=PVETAF(ILEVV+2)-PVETAF(ILEVV+1)
        ZDEN1=PVETAH(ILEVV+1)-PVETAH(ILEVV)
        ZDEN2=PVETAH(ILEVV+2)-PVETAH(ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=_HALF_*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,2,1)=_HALF_*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=_HALF_*ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=_HALF_*ZNUM/ZDEN2

      ELSEIF (ILEVV == 0) THEN
        PVINTW(JROF,JLEV,2)=_ONE_-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=_ZERO_
        ZNUM=PVETAF(ILEVV+2)-PVETAF(ILEVV+1)
        ZDEN1=PVETAH(ILEVV+1)-PVETAH(ILEVV)
        ZDEN2=PVETAH(ILEVV+2)-PVETAH(ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=_ZERO_
        PVDERW(JROF,JLEV,2,1)=ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=_HALF_*ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=_HALF_*ZNUM/ZDEN2
      ELSEIF (ILEVV == KFLEV-2) THEN
        PVINTW(JROF,JLEV,2)=_ONE_-PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,3)=PDVER(JROF,JLEV)
        PVINTW(JROF,JLEV,4)=_ZERO_
        ZNUM=PVETAF(ILEVV+2)-PVETAF(ILEVV+1)
        ZDEN1=PVETAH(ILEVV+1)-PVETAH(ILEVV)
        ZDEN2=PVETAH(ILEVV+2)-PVETAH(ILEVV+1)
        PVDERW(JROF,JLEV,1,1)=_HALF_*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,2,1)=_HALF_*ZNUM/ZDEN1
        PVDERW(JROF,JLEV,1,2)=ZNUM/ZDEN2
        PVDERW(JROF,JLEV,2,2)=_ZERO_

      ENDIF
    ENDDO
  ENDDO
ENDIF

!     ----------------------------------------------------------------

!*       2.    2D MODEL AND CASES IN THE 3D MODEL WHERE ONLY
!              2D INTERPOLATIONS ARE NEEDED.
!              ---------------------------------------------


!        2.01  Coordinates and weights for bilinear interpolations.

IF (KWIS == 201) THEN

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF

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
      KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)

      IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
      ENDIF

      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEV

    ENDDO
  ENDDO

ENDIF

!        2.02  Coordinates and weights for horizontal cubic Hermite
!              interpolations.

IF (KWIS == 202) THEN

  CALL ABOR1
!   Aladin case hasn't been implemented yet.

ENDIF

!        2.03  Coordinates and weights for 12 points interpolations.

IF (KWIS == 203) THEN

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ZDA=PLAT(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-_ONE_
      ZDC=ZDA-_TWO_
      ZDD=ZDA-3._JPRB
      PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/_TWO_
      PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/_TWO_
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
      KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)

      IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0))=4
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
        MASK_SL2(KL0(JROF,JLEV,3))=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

    ENDDO
  ENDDO

ENDIF

!        2.04  Coordinates and weights for 12 points interpolations.
!              3D terms in non interpolating vertical scheme.

IF (KWIS == 204) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ZDA=PLAT(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-_ONE_
      ZDC=ZDA-_TWO_
      ZDD=ZDA-3._JPRB
      PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/_TWO_
      PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/_TWO_
      PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB

      ILO =INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEV  =KVAUTN(NINT(PLEV(JROF,JLEV)*ZFAC))
! ADJUSTMENT OF ILEV BY +/-1 IF NECESSARY:
      IF(PLEV(JROF,JLEV) < PVETAF(ILEV)) THEN
        ILEVM1=MAX(ILEV-1,1)
        IF(ABS(PLEV(JROF,JLEV)-PVETAF(ILEVM1)) <&
         &PVETAF(ILEV)-PLEV(JROF,JLEV)) ILEV=ILEVM1
      ELSE
        ILEVP1=MIN(ILEV+1,KFLEV)
        IF(ABS(PVETAF(ILEVP1)-PLEV(JROF,JLEV)) <&
         &PLEV(JROF,JLEV)-PVETAF(ILEV)) ILEV=ILEVP1
      ENDIF

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)

      IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0))=4
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
        MASK_SL2(KL0(JROF,JLEV,3))=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

    ENDDO
  ENDDO

ENDIF

!        2.05  12 points interpolation for 2D and 3D terms in the case
!              of non interpolating vertical scheme.

IF (KWIS == 205) THEN

  ZFAC=PVRLEVX/(PVETAF(KFLEV+1)-PVETAF(0))

  DO JLEV=1,KFLEV
    IF (KHOR == 0) ILEV=JLEV
    IF (KHOR == 1) ILEV=KFLDN
    DO JROF=KSTART,KPROF

      ILAG=INT(PLAT(JROF,JLEV))-1
      ILA=ILAG - NFRSTLOFF
      PDLAT(JROF,JLEV)=PLAT(JROF,JLEV)-REAL(ILAG+1,JPRB)
      ZDA=PLAT(JROF,JLEV)-REAL(ILAG,JPRB)
      ZDB=ZDA-_ONE_
      ZDC=ZDA-_TWO_
      ZDD=ZDA-3._JPRB
      PCLA(JROF,JLEV,2)= ZDA    *ZDC*ZDD/_TWO_
      PCLA(JROF,JLEV,3)=-ZDA*ZDB    *ZDD/_TWO_
      PCLA(JROF,JLEV,4)= ZDA*ZDB*ZDC    /6._JPRB

      ILO =INT(PLON(JROF,JLEV))-1
      PDLO(JROF,JLEV,0)=PLON(JROF,JLEV)-REAL(ILO+1,JPRB)
      PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,0)
      PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,0)

      ILEVV =KVAUTN(NINT(PLEV(JROF,JLEV)*ZFAC))
! ADJUSTMENT OF ILEVV BY +/-1 IF NECESSARY:
      IF(PLEV(JROF,JLEV) < PVETAF(ILEVV)) THEN
        ILEVM1=MAX(ILEVV-1,1)
        IF(ABS(PLEV(JROF,JLEV)-PVETAF(ILEVM1)) <&
         &PVETAF(ILEVV)-PLEV(JROF,JLEV)) ILEVV=ILEVM1
      ELSE
        ILEVP1=MIN(ILEVV+1,KFLEV)
        IF(ABS(PVETAF(ILEVP1)-PLEV(JROF,JLEV)) <&
         &PLEV(JROF,JLEV)-PVETAF(ILEVV)) ILEVV=ILEVP1
      ENDIF

      ILA1=ILA+1
      ILA1=MIN(MAX(ILA1,KGLN),KDGUX-NFRSTLOFF)
      ILA2=ILA+2
      ILA2=MIN(MAX(ILA2,KGLN),KDGUX-NFRSTLOFF)
      ILA3=ILA+3
      ILA3=MIN(MAX(ILA3,KGLN),KDGUX-NFRSTLOFF)
      ILA =MIN(MAX(ILA ,KGLN),KDGUX-NFRSTLOFF)
      ILO =MIN(MAX(ILO,IDLUN1),IDLUX1)
      KL0(JROF,JLEV,0)=IADDR(ILA )+NSLEXT(ILO,ILA)
      KL0(JROF,JLEV,1)=IADDR(ILA1)+NSLEXT(ILO,ILA1)
      KL0(JROF,JLEV,2)=IADDR(ILA2)+NSLEXT(ILO,ILA2)
      KL0(JROF,JLEV,3)=IADDR(ILA3)+NSLEXT(ILO,ILA3)

      IF(NPROC.GT.1.AND.LSLONDEM_ACTIVE)THEN
        MASK_SL2(KL0(JROF,JLEV,0))=4
        MASK_SL2(KL0(JROF,JLEV,1))=4
        MASK_SL2(KL0(JROF,JLEV,2))=4
        MASK_SL2(KL0(JROF,JLEV,3))=4
      ENDIF

      KL0(JROF,JLEV,0)=KL0(JROF,JLEV,0)+KPROMA*ILEVV
      KL0(JROF,JLEV,1)=KL0(JROF,JLEV,1)+KPROMA*ILEVV
      KL0(JROF,JLEV,2)=KL0(JROF,JLEV,2)+KPROMA*ILEVV
      KL0(JROF,JLEV,3)=KL0(JROF,JLEV,3)+KPROMA*ILEVV

    ENDDO
  ENDDO

ENDIF

RETURN
END SUBROUTINE ELASCAW

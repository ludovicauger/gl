SUBROUTINE SUEHOW1(KDGSA,KDGEN,KFRSTLOFF,KPROMA,KEND,&
 & KBINL,LDML,PLAT,PLON,&
 & PDELX,PDELY,KDLON,KDGLG,&
 & KLA,KLON,KLONN,KLOS,KLOSS,PDLAT,PDLO)  

!**** *SUEHOW1* - Computes the coordinates of nearest points of an
!****             interpolation point for FULL-POS/ALADIN.

!     Purpose.
!     -------
!       Determines the interpolation grid for 16 points
!       interpolations for FULL-POS fields.
!       Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!       Contrary to ARPEGE, points 13, 5, 6, 14 are at the south,
!        points 15, 11, 12, 16 are at the north (numbering of gp from S to N).
!       - computation of the latitude and the longitude of the
!         points numbered 13, 7, 9, 15.
!       - computation of linear weights.
!       Storage of coordinates and weights.

!       For distributed memory SUEHOW1 is executed locally on each processor
!       (iproca,iprocb).
!       Abbreviation DM-global means 'variable global for all processors'.
!       Abbreviation DM-local means 'variable local for each processor
!        iproca and iprocb'.

!**   Interface.
!**   ---------
!**   CALL SUEHOW1(...)
!**
!        Explicit arguments :
!        --------------------

!     INPUT:
!      KDGSA     : Lower DM-locally numbered row 'jgl' involved (DM-local).
!      KDGEN     : Upper DM-locally numbered row 'jgl' involved (DM-local).
!      KFRSTLOFF : Difference 'DM-global numbering of rows' -
!                  'DM-local numbering of rows'
!                  KFRSTLOFF=0 if not distributed memory (DM-local).
!      KPROMA    : Length of output vector, to which data are interpolated (DM-local).
!      KEND      : Actual length of output vector, to which data are interpolated (DM-local).
!      KBINL     : Options for choice of interpolations (DM-global):
!                  = 0 ==> 12 points interpolation
!                  = 1 ==> bilinear interpolation
!      LDML      : Multilinear interpolations (DM-global).
!      PLAT      : Y-coordinates of output grid (DM-local).
!      PLON      : X-coordinates of output grid  (DM-local).
!      PDELX     : ALADIN grid distance in x-direction (DM-global).
!      PDELY     : ALADIN grid distance in y-direction (DM-global).
!      KDLON     : last column index of C+I+E zone (DM-global)
!      KDGLG     : last row index of C+I+E zone (DM-global)

!     OUTPUT (all of them are DM-local):
!      KLA       : Row index of the point numbered 1.
!      KLON      : Column index of the point numbered 7.
!      KLONN     : Column index of the point numbered 13.
!      KLOS      : Column index of the point numbered 9.
!      KLOSS     : Column index of the point numbered 15.
!      PDLAT     : Meridian linear weights.
!      PDLO      : Zonal linear weights.

!        Implicit arguments :
!        --------------------
!        none

!     Method.
!     -------
!        See documentation about FULL-POS.

!     Externals.
!     ----------
!        No external.

!     Reference.
!     ----------

!     Author.
!     -------
!     Author : C. FISCHER after the two routines:
!      - " SUHOW1 " by K. YESSAD (august 97)
!      - " SUEHOW " by G. RADNOTI (december 95)
!      - " ELASCAW " by M. JANOUSEK (november 96)
!     Date   : OCTOBER 1997.

!     Modifications
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (oct 2010): multi-linear interpolations + cleanings.
!      R. El Khatib 27-Jul-2016 free interpolations over C+I+E
!     ---------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ---------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSA
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGEN
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLOFF
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KBINL
LOGICAL           ,INTENT(IN)    :: LDML
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KEND)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KEND)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELX
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELY
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGLG
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLA(KPROMA)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLON(KPROMA)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLONN(KPROMA)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLOS(KPROMA)
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLOSS(KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(4,KPROMA)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(0:3,4,KPROMA)

!     ---------------------------------------------------------------------

REAL(KIND=JPRB) :: ZYIN(KDGSA:KDGEN)
REAL(KIND=JPRB) :: ZDLO_1, ZDLO_4, ZTHIRD

INTEGER(KIND=JPIM) :: ILA, ILAG, JLEN, JY  
INTEGER(KIND=JPIM) :: ILO(KPROMA)

REAL(KIND=JPRB) :: ZDLAT1, ZDLAT4
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEHOW1',0,ZHOOK_HANDLE)
!     ---------------------------------------------------------------------

!*       0. INITIAL SETTING.
!           ----------------

ZDLO_1 = 0.0_JPRB
ZDLO_4 = 0.0_JPRB
IF (LDML) ZTHIRD=1.0_JPRB/3.0_JPRB

DO JY = KDGSA,KDGEN
  ZYIN(JY) = PDELY*REAL(JY+KFRSTLOFF-1,JPRB)
ENDDO

!     ---------------------------------------------------------------------

!*       1. LOOP OVER ALL OUTPUT GRID NETWORK
!           ---------------------------------

!*       1.1. Compute KLA and meridian weights

DO JLEN = 1,KEND
  ILAG = INT(PLAT(JLEN)/PDELY) + 1
  ILA  = ILAG - KFRSTLOFF
  KLA(JLEN) = ILA

  ZDLAT1=PLAT(JLEN)-ZYIN(KLA(JLEN))
  PDLAT(1,JLEN)=ZDLAT1
  IF (LDML) THEN
    ZDLAT4=ZTHIRD*(PLAT(JLEN)-ZYIN(KLA(JLEN)-1))
    !! ky: or maybe this?: ZDLAT4=ZTHIRD*(PLAT(JLEN)-ZYIN(KLA(JLEN)-1))
    PDLAT(2,JLEN)=ZDLAT4
    PDLAT(3,JLEN)=ZDLAT1
    PDLAT(4,JLEN)=ZDLAT4
  ENDIF

ENDDO

!*       1.2. Compute KLONN, KLON, KLOS, KLOSS and zonal weights

DO JLEN = 1,KEND

  ILO(JLEN)=INT(PLON(JLEN)/PDELX)+1
  KLONN(JLEN)=ILO(JLEN)-1
  KLON(JLEN)=ILO(JLEN)-1
  KLOS(JLEN)=ILO(JLEN)-1
  KLOSS(JLEN)=ILO(JLEN)-1

  ZDLO_1=PLON(JLEN)/PDELX+ 1.0_JPRB-REAL(ILO(JLEN),JPRB)
  IF(KBINL == 0) PDLO(0,1,JLEN)=ZDLO_1
  PDLO(1,1,JLEN)=ZDLO_1
  PDLO(2,1,JLEN)=ZDLO_1
  IF(KBINL == 0) PDLO(3,1,JLEN)=ZDLO_1

  IF (LDML) THEN 
    ZDLO_4=PLON(JLEN)/PDELX+ 1.0_JPRB-REAL(ILO(JLEN)-1,JPRB)
    !! ky: or maybe this?: ZDLO_4=PLON(JLEN)/PDELX+ 1.0_JPRB-REAL(ILO(JLEN)-1,JPRB)
    PDLO(1,2,JLEN)=ZDLO_1
    PDLO(2,2,JLEN)=ZDLO_1
    PDLO(1,3,JLEN)=ZDLO_4
    PDLO(2,3,JLEN)=ZDLO_4
    PDLO(1,4,JLEN)=ZDLO_4
    PDLO(2,4,JLEN)=ZDLO_4
  ENDIF

ENDDO

!     ---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEHOW1',1,ZHOOK_HANDLE)
END SUBROUTINE SUEHOW1

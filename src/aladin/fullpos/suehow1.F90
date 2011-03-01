SUBROUTINE SUEHOW1(KDGLG,&
 & KDGSA,KDGEN,KFRSTLOFF,PI,KLOEN,&
 & KBINL,PLAT,PLON,KLEN,&
 & PDELX,PDELY,&
 & KDLUN,KDLUX,KDGUN,KDGUX,&
 & KLA,KLON,KLONN,KLOS,KLOSS,&
 & PDLAT,PDLO,PDLO1,PDLO2,PDLO3)  

!**** *SUEHOW1* - Computes the coordinates of nearest points of an
!****             interpolation point for FULL-POS/ALADIN.
!****

!     Purpose.
!     -------
!       Determines the interpolation grid for 12 points interpolations or
!       bilinear interpolations for FULL-POS fields.
!       Numbering of the points (I is the interpolation point):
!                     13       5       6      14

!                      7       1       2       8
!                                 (I)
!                      9       3       4      10

!                     15      11      12      16
!       Points number 1 to 12 are used if 12 points interpolations.
!       Points number 1 to 4 are used if bilinear interpolations.
!       - computation of the latitude and the longitude of the
!         points numbered 13, 7, 9, 15.
!       - computation of linear weights.
!       - unlike ARPEGE, latitudes are always contiguous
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
!      KDGLG     : Actual number of rows in input arrays
!                  (DM-global).
!      KDGSA     : Second lower dimension in input arrays
!                  (DM-local).
!      KDGEN     : Second upper dimension in input arrays
!                  (DM-local).
!      KFRSTLOFF : Difference 'DM-global numbering of rows' -
!                  'DM-local numbering of rows'
!                  KFRSTLOFF=0 if not distributed memory.
!                  (DM-local).
!      PI        : Constant PI.
!                  (DM-global)
!      KLOEN     : Input truncature including extra columns
!                  (DM-global, but only elements KDGSA+KFRSTLOFF to
!                  KDGEN+KFRSTLOFF are provided here).
!      KBINL     : Options for choice of interpolations:
!                  = 0 ==> 12 points interpolation
!                  = 1 ==> bilinear interpolation
!                  (DM-global).
!      PLAT      : Y-coordinates of output grid
!                  (DM-local).
!      PLON      : X-coordinates of output grid
!                  (DM-local).
!      KLEN      : Length of output vector, to which data are interpolated.
!                  (DM-local).
!      PDELX     : ALADIN GRID DISTANCE IN X DIRECTION
!                  (DM-global)
!      PDELY     : ALADIN GRID DISTANCE IN Y DIRECTION
!                  (DM-global)

!      KDLUN     : FIRST COLUMN INDEX OF C+I ZONE
!                  (DM-global)
!      KDLUX     : LAST  COLUMN INDEX OF C+I ZONE
!                  (DM-global)
!      KDGUN     : FIRST ROW    INDEX OF C+I ZONE
!                  (DM-global)
!      KDGUX     : LAST  ROW    INDEX OF C+I ZONE
!                  (DM-global)

!     OUTPUT:
!      KLA       : First south row vector
!                  (DM-local).
!      KLON      : Column point number immediatly to the south-west= point 3
!                  (DM-local).
!      KLONN     : Column nearest point number immediatly to the south
!                  of KLON= point 11
!                  (DM-local).
!      KLOS      : Column point number immediatly to the north-west= point 1
!                  (DM-local).
!      KLOSS     : Column nearest point number immediatly to the north
!                  of KLOS= point 5
!                  (DM-local).
!      PDLAT     : North-south linear weight.
!                  (DM-local).
!      PDLO      : Zonal linear weight for the row of the point numbered 5.
!                  (DM-local).
!      PDLO1     : Zonal linear weight for the row of the point numbered 1.
!                  (DM-local).
!      PDLO2     : Zonal linear weight for the row of the point numbered 3.
!                  (DM-local).
!      PDLO3     : Zonal linear weight for the row of the point numbered
!                  11.
!                  (DM-local).

!        Implicit arguments :
!        --------------------
!        none

!     Method.
!     -------
!        See documentation about FULL-POS.

!     Externals.
!     ----------

!        No external.
!        Called by SU3FPOS.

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ---------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ---------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDGSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFRSTLOFF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM)               :: KDGLG ! Argument NOT used
REAL(KIND=JPRB)                  :: PI ! Argument NOT used
INTEGER(KIND=JPIM)               :: KLOEN(KDGSA+KFRSTLOFF:KDGEN+KFRSTLOFF) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KBINL 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLAT(KLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLON(KLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELY 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLUX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDGUX 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLA(KLEN) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLON(KLEN) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLONN(KLEN) 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KLOS(KLEN) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KLOSS(KLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLAT(KLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO(KLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO1(KLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO2(KLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDLO3(KLEN) 

!     ---------------------------------------------------------------------

REAL(KIND=JPRB) :: ZYIN(KDGSA:KDGEN)

INTEGER(KIND=JPIM) :: ILA, ILA1, ILA10, ILA11, ILA12, ILA2, ILA3,&
 & ILA4, ILA5, ILA6, ILA7, ILA8, ILA9, ILAG, &
 & ILO1, ILO10, ILO11, ILO12, ILO2, ILO3, ILO4, &
 & ILO5, ILO6, ILO7, ILO8, ILO9, JLEN, JY  

REAL(KIND=JPRB) :: ZDLON, ZDLONN, ZDLOS, ZDLOSS, ZDXN, ZDXNN,&
 & ZDXS, ZDXSS, ZDY, ZFRL, ZLAO, ZLOO  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUEHOW1',0,ZHOOK_HANDLE)
!     ---------------------------------------------------------------------

!*       0. INITIAL SETTING.
!           ----------------

DO JY = KDGSA,KDGEN
  ZYIN(JY) = PDELY*REAL(JY+KFRSTLOFF-KDGUN,JPRB)
ENDDO
ZLAO = 0.0_JPRB
ZLOO = 0.0_JPRB
ZDLON = 0.0_JPRB
ZDLOS = 0.0_JPRB
ZDLONN= 0.0_JPRB
ZDLOSS= 0.0_JPRB
ZDXN = 0.0_JPRB
ZDXS = 0.0_JPRB
ZDXNN= 0.0_JPRB
ZDXSS= 0.0_JPRB

!*       1. LOOP OVER ALL OUTPUT GRID NETWORK
!           ---------------------------------

DO JLEN = 1,KLEN

!*       1.1. LOCATE FIRST ROW NUMBER (KLA(JLEN)) TO THE SOUTH
!             (after ELASCAW)

  ZFRL = PLAT(JLEN)/PDELY
  ILAG = INT(ZFRL) + 1
  ILAG = MIN(MAX(ILAG,KDGUN),KDGUX)
  ILA  = ILAG - KFRSTLOFF
  KLA(JLEN) = ILA
ENDDO

DO JLEN = 1,KLEN

  ZLAO = PLAT(JLEN)
  ZLOO = PLON(JLEN)

!*       1.2. LOCATE ALL THE REMAINING LAT-LON POSITIONS:
!*            e.g. THE TWO Y POINT NUMBERS IMMEDIATELY
!*            TO THE WEST (KLON(JLEN) AND KLOS(JLEN)) etc...
!   / Remark: hereafter klon,klonn mean south and klos,kloss mean north,
!             i.e. just the opposite of what one would expect; This is
!             because the indexing convention of rows is
!             just the opposite in ARPEGE  and ALADIN./

  ZDLON = PDELX
  ZDLOS = PDELX
  ZFRL  = PLON(JLEN)/PDELX
  KLON(JLEN)=INT(ZFRL)+1
  KLON(JLEN)=MIN(MAX(KLON(JLEN),KDLUN),KDLUX)
  ILO1=KLON(JLEN)
  ILA1=KLA(JLEN)
  ILO2=MIN(KLON(JLEN)+1,KDLUX)
  ILA2=KLA(JLEN)
  ILO3=KLON(JLEN)
  ILA3=MIN(KLA(JLEN)+1,KDGUX)
  ILO4=MIN(KLON(JLEN)+1,KDLUX)
  ILA4=MIN(KLA(JLEN)+1,KDGUX)
!jfe    KLOS(JLEN)=ILO4
  KLOS(JLEN)=ILO3

  IF(KBINL == 0) THEN

    ZDLONN = PDELX
    ZDLOSS = PDELX
    ILO5=KLON(JLEN)
    ILA5=MAX(KLA(JLEN)-1,KDGUN)
    ILO6=MIN(KLON(JLEN)+1,KDLUX)
    ILA6=MAX(KLA(JLEN)-1,KDGUN)
    ILO7=MAX(KLON(JLEN)-1,KDLUN)
    ILA7=KLA(JLEN)
    ILO8=MIN(KLON(JLEN)+2,KDLUX)
    ILA8=KLA(JLEN)
    ILO9=MAX(KLON(JLEN)-1,KDLUN)
    ILA9=MIN(KLA(JLEN)+1,KDGUX)
    ILO10=MIN(KLON(JLEN)+2,KDLUX)
    ILA10=MIN(KLA(JLEN)+1,KDGUX)
    ILO11=KLON(JLEN)
    ILA11=MIN(KLA(JLEN)+2,KDGUX)
    ILO12=MIN(KLON(JLEN)+1,KDLUX)
    ILA12=MIN(KLA(JLEN)+2,KDGUX)
    KLONN(JLEN)  = ILO5
!jfe      KLOSS(JLEN)  = ILO12
    KLOSS(JLEN)  = ILO11

  ENDIF

!*       1.3. COMPUTE DIFFERENCES IN LAT-LON
!*            (ABSOLUTE VALUE, TO BE DIVIDED LATER)

  ZDY = ZLAO - ZYIN(KLA(JLEN))
  PDLAT(JLEN) = ZDY
  ZDXN = ZLOO/ZDLON + 1.0_JPRB - KLON(JLEN)
  ZDXS = ZLOO/ZDLOS + 1.0_JPRB - KLOS(JLEN)
  IF (KBINL == 0) THEN
    ZDXNN = ZLOO/ZDLONN + 1.0_JPRB - KLONN(JLEN)
    ZDXSS = ZLOO/ZDLOSS + 1.0_JPRB - KLOSS(JLEN)
  ENDIF
  PDLO1(JLEN) = ZDXN
  PDLO2(JLEN) = ZDXS
  PDLO(JLEN)  = ZDXNN
  PDLO3(JLEN) = ZDXSS

!*      1.4. CHANGE KLON,KLONN,KLOS,KLOSS TO THE WESTERN EDGE
!            thus, they concern points 9,15,7,13
!            while the weights PDLO(i) concern the inner points 3,11,1,5
!*********** do not set between kdlun/kdlux because
!*********** it is a starting adress

  KLON(JLEN)=KLON(JLEN)-1
  KLOS(JLEN)=KLOS(JLEN)-1

  IF (KBINL == 0) THEN
    KLONN(JLEN)=KLONN(JLEN)-1
    KLOSS(JLEN)=KLOSS(JLEN)-1
  ENDIF

ENDDO

!     -----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEHOW1',1,ZHOOK_HANDLE)
END SUBROUTINE SUEHOW1

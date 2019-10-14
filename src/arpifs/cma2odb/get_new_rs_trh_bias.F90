SUBROUTINE GET_NEW_RS_TRH_BIAS

!**** SUBROUTINE GET_NEW_RS_TRH_BIAS - READ IN RS T BIAS CORRECTION PARAMETERS

!        D. VASILJEVIC     ECMWF     13/10/03

!     PURPOSE
!     -------

!        READ IN RS T BIAS CORRECTION TABLES 1, 2 AND 3

!**   INTERFACE
!     ---------

!        CALL GET_NEW_RS_TRH_BIAS

!        GET_NEW_RS_TRH_BIAS IS CALLED  FROM DEFRUN

!     METHOD
!     ------

!        DB IS OPEND AND READ AND RELEVANT PARAMETERS COPIED INTO ARRAYS.


!     EXTERNALS
!     ---------


!       ODB_OPEN
!       ODB_ADDVIEW
!       ABOR1
!       ODB_SELECT
!       ODB_GET
!       ODB_CANCEL
!       ODB_SWAPOUT
!       LNKDB2
!       ODB_CLOSE


!     MODIFICATIONS
!     -------------

<<<<<<< HEAD:src/odb/cma2odb/get_new_rs_trh_bias.F90
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
=======
USE PARKIND1  ,ONLY : JPIM     ,JPRD
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/get_new_rs_trh_bias.F90

USE ODB_MODULE
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMRSTRHBIAS
USE YOMANCS  , ONLY : NMDI     ,RMDI
USE YOMMKODB , ONLY : L_T_REF_SONDE_BIAS_ADJUST,  C_T_REF_SONDE_NAME,  N_T_REF_SONDE_CODE, &
                     &L_RH_REF_SONDE_BIAS_ADJUST, C_RH_REF_SONDE_NAME, N_RH_REF_SONDE_CODE
USE YOMLUN   , ONLY : NULOUT
IMPLICIT NONE

REAL(KIND=JPRD)      ,    ALLOCATABLE :: ZRSTRHBIAS_HDR    (:,:  ),ZRSTRHBIAS_BODY (:,:  )
INTEGER(KIND=JPIM)   ,    ALLOCATABLE :: ILNKBH2BB         (:    ),IRSTRHBIAS_HDR  (:    )

CHARACTER(LEN=20 )     :: CLODBNAME
CHARACTER(LEN=30 )     :: CLVIEW1               ,CLVIEW2

REAL(KIND=JPRD)        :: X, XM, B, YM
REAL(KIND=JPRD)        :: ZHOOK_HANDLE
INTEGER(KIND=JPIM)     :: INO_HEADER_ROWS       ,INO_HEADER_COLS
INTEGER(KIND=JPIM)     :: INO_BODY_ROWS         ,INO_BODY_COLS
INTEGER(KIND=JPIM)     :: IC    , IH    , ISTART_COL, IPOOLS, IPOOL, ILEVEL
INTEGER(KIND=JPIM)     :: JCOUNTRY, JSONDE, JBODY , JLEVEL, JBCOR, JBCORP, jpr, jpool
LOGICAL                :: LLPRINT

!
!
!  -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GET_NEW_RS_TRH_BIAS',0,ZHOOK_HANDLE)

!        0.     GENERAL PRESET
!               --------------
!
LLPRINT         = .FALSE.
WRITE(NULOUT,'(''0GET_NEW_RS_TRH_BIAS; START '')')
CALL FLUSH(NULOUT)
!
!  -------------------------------------------------------------------

!        1.     COUNTRY WIDE RIDIOSONDE T/RH BIAS CORRECTION DATA BASE
!               ------------------------------------------------------

WRITE(NULOUT,'('' COUNTRY WIDE RIDIOSONDE T and RH BIAS DATA BASE '')')
CALL FLUSH(NULOUT)

!*          1.0         PRESET

IPOOLS          = 0
CLODBNAME       = 'COUNTRYRSTRHBIAS'

!*          1.1         OPEN DB (ODB LOOKALIKE)

IH      = ODB_OPEN(CLODBNAME,'READONLY',IPOOLS)


!*          1.2         SETUP VIEWS

CLVIEW1 = 'countryrstrhhdr'
CLVIEW2 = 'countryrstrhbody'

IC      = ODB_ADDVIEW(IH,CLVIEW1)
IC      = ODB_ADDVIEW(IH,CLVIEW2)

!*          1.3         LOOP OVER POOLS

WRITE(NULOUT,'('' NO. OF POOLS: '',I10)') IPOOLS
CALL FLUSH(NULOUT)

!COUNTRY_POOLS_LOOP: do jpool = 1 , ipools
!  ipool = jpool

!*          1.3.0       ONLY USE YEARLY BIAS (POOL 13)

  ipool = 13
  WRITE(NULOUT,'('' PROCESSING POOL NO.: '',I10)') ipool
  CALL FLUSH(NULOUT)

!*          1.3.1       VIEW1 SELECT/ALLOCATE/GET

  IC                    = ODB_SELECT(IH,CLVIEW1,INO_HEADER_ROWS,INO_HEADER_COLS,REPLICATE_PE=-1,poolno=ipool)
  NO_TRH_BIAS_COUNTRIES = INO_HEADER_ROWS
  ALLOCATE(ZRSTRHBIAS_HDR(NO_TRH_BIAS_COUNTRIES, 0:INO_HEADER_COLS))
  IC                    = ODB_GET   (IH,CLVIEW1,ZRSTRHBIAS_HDR ,INO_HEADER_ROWS,poolno=ipool)
  WRITE(NULOUT,'('' INO_HEADER_ROWS      : '',I10)') INO_HEADER_ROWS
  WRITE(NULOUT,'('' INO_HEADER_COLS      : '',I10)') INO_HEADER_COLS
  WRITE(NULOUT,'('' NO_TRH_BIAS_COUNTRIES: '',I10)') NO_TRH_BIAS_COUNTRIES
  CALL FLUSH(NULOUT)

  ALLOCATE(M_COUNTRY_SQN (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(C_STID_FROM   (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(C_STID_TO     (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(M_STID_FROM   (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(M_STID_TO     (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(M_LAT_FROM    (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(M_LAT_TO      (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(M_LON_FROM    (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(M_LON_TO      (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(M_COUNTRY_P   (NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(C_COUNTRY_NAME(NO_TRH_BIAS_COUNTRIES))

!*          1.3.2       VIEW2 SELECT/ALLOCATE/GET

  IC               = ODB_SELECT(IH,CLVIEW2,INO_BODY_ROWS,INO_BODY_COLS,REPLICATE_PE=-1,poolno=ipool)
  NO_TRH_BIAS_LEVELS = INO_BODY_ROWS/INO_HEADER_ROWS
! NO_TRH_BIAS_CORRS  = ((INO_BODY_COLS-2)/2)/(3+3)
  NO_TRH_BIAS_CORRS  = ((INO_BODY_COLS-2)/2)/(3  )
  ALLOCATE(ZRSTRHBIAS_BODY(INO_BODY_ROWS,0:INO_BODY_COLS))
  IC               = ODB_GET   (IH,CLVIEW2,ZRSTRHBIAS_BODY,INO_BODY_ROWS,poolno=ipool)

  WRITE(NULOUT,'('' INO_BODY_ROWS     : '',I10)') INO_BODY_ROWS
  WRITE(NULOUT,'('' INO_BODY_COLS     : '',I10)') INO_BODY_COLS
  WRITE(NULOUT,'('' NO_TRH_BIAS_LEVELS: '',I10)') NO_TRH_BIAS_LEVELS
  WRITE(NULOUT,'('' NO_TRH_BIAS_CORRS : '',I10)') NO_TRH_BIAS_CORRS

  ALLOCATE(R_COUNTRY_LEV               (                  NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_COUNTRIES))
  ALLOCATE( T_COUNTRY_COR_vs_all_mean  (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_COUNTRIES))
  ALLOCATE( T_COUNTRY_COR_vs_day_mean  (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_COUNTRIES))
  ALLOCATE( T_COUNTRY_COR_vs_night_mean(NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(RH_COUNTRY_COR_vs_all_mean  (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(RH_COUNTRY_COR_vs_day_mean  (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_COUNTRIES))
  ALLOCATE(RH_COUNTRY_COR_vs_night_mean(NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_COUNTRIES))


!*          1.3.3       VIEW1/VIEW2 CANCEL/SWAPOUT

  IC      = ODB_CANCEL   (IH,CLVIEW1,poolno=ipool)
  IC      = ODB_CANCEL   (IH,CLVIEW2,poolno=ipool)

  IC      = ODB_SWAPOUT  (IH, '*'   ,poolno=ipool)
  IC      = ODB_SWAPOUT  (IH, '*'   ,poolno=ipool)


!*          1.3.3       ALLOCATE LINK/INTEGER(HEADER) ARRAY

  ALLOCATE(ILNKBH2BB     (NO_TRH_BIAS_COUNTRIES+1))
  ALLOCATE(IRSTRHBIAS_HDR(NO_TRH_BIAS_COUNTRIES  ))

!*          1.3.3       LINK

  ISTART_COL = 1
  IRSTRHBIAS_HDR(:) = ZRSTRHBIAS_HDR(:,37)
  CALL LNKDB2(1, &
             &IRSTRHBIAS_HDR,NO_TRH_BIAS_COUNTRIES,NO_TRH_BIAS_COUNTRIES,ISTART_COL, 1, &
             &1, ILNKBH2BB)

!*          1.3.4       LOOP OVER COUNTRIES

  COUNTRY_LOOP: DO JCOUNTRY  =  1 , NO_TRH_BIAS_COUNTRIES
    M_COUNTRY_SQN(JCOUNTRY) = ZRSTRHBIAS_HDR(JCOUNTRY, 1)

    M_LAT_FROM   (JCOUNTRY) = ZRSTRHBIAS_HDR(JCOUNTRY, 7)
    M_LAT_TO     (JCOUNTRY) = ZRSTRHBIAS_HDR(JCOUNTRY, 8)
    M_LON_FROM   (JCOUNTRY) = ZRSTRHBIAS_HDR(JCOUNTRY, 9)
    M_LON_TO     (JCOUNTRY) = ZRSTRHBIAS_HDR(JCOUNTRY,10)

    M_STID_FROM  (JCOUNTRY) = ZRSTRHBIAS_HDR(JCOUNTRY, 3)
    WRITE(C_STID_FROM(JCOUNTRY)(1:8),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY, 4)
    M_STID_TO    (JCOUNTRY) = ZRSTRHBIAS_HDR(JCOUNTRY, 5)
    WRITE(C_STID_TO  (JCOUNTRY)(1:8),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY, 6)

    M_COUNTRY_P  (JCOUNTRY) = ZRSTRHBIAS_HDR(JCOUNTRY,27)

    WRITE(C_COUNTRY_NAME(JCOUNTRY)( 1: 8),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY,28)
    WRITE(C_COUNTRY_NAME(JCOUNTRY)( 9:16),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY,29)
    WRITE(C_COUNTRY_NAME(JCOUNTRY)(17:24),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY,30)
    WRITE(C_COUNTRY_NAME(JCOUNTRY)(25:32),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY,31)
    WRITE(C_COUNTRY_NAME(JCOUNTRY)(33:40),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY,32)
    WRITE(C_COUNTRY_NAME(JCOUNTRY)(41:48),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY,33)
    WRITE(C_COUNTRY_NAME(JCOUNTRY)(49:56),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY,34)
    WRITE(C_COUNTRY_NAME(JCOUNTRY)(57:64),'(A8)') ZRSTRHBIAS_HDR(JCOUNTRY,35)

    IF(LLPRINT) THEN
      WRITE(NULOUT,'('' '')')
      WRITE(NULOUT,'('' COUNTRY INFO: '',I5,X,I4,1x,2(A,x),1x,7(i8,x),A)') JCOUNTRY,&
       &M_COUNTRY_SQN(JCOUNTRY),C_STID_FROM(JCOUNTRY),C_STID_TO(JCOUNTRY),M_STID_FROM(JCOUNTRY),M_STID_TO(JCOUNTRY),&
       &M_LAT_FROM(JCOUNTRY),M_LAT_TO(JCOUNTRY),M_LON_FROM(JCOUNTRY),M_LON_TO(JCOUNTRY),&
       &M_COUNTRY_P(JCOUNTRY),trim(C_COUNTRY_NAME(JCOUNTRY))
      CALL FLUSH(NULOUT)
    ENDIF

!*          1.3.5       LOOP OVER BODY ENTRIES

    BODY_LOOP_1: DO JBODY = ILNKBH2BB(JCOUNTRY),ILNKBH2BB(JCOUNTRY+1)-1,NO_TRH_BIAS_LEVELS

!*          1.3.6       LOOP OVER LEVELS

      LEVEL_LOOP_1: DO JLEVEL = 1 , NO_TRH_BIAS_LEVELS

!*          1.3.6.2     STORE PRESSURE

        ILEVEL = JLEVEL-1
        R_COUNTRY_LEV(JLEVEL,JCOUNTRY) = ZRSTRHBIAS_BODY(JBODY+ILEVEL, 2)

!*          1.3.6.3     COPY BIAS CORRECTIONS

        T_COUNTRY_COR_vs_all_mean   (:,JLEVEL,JCOUNTRY) = ZRSTRHBIAS_BODY(JBODY+ILEVEL, 3: 7)
        RH_COUNTRY_COR_vs_all_mean  (:,JLEVEL,JCOUNTRY) = ZRSTRHBIAS_BODY(JBODY+ILEVEL, 8:12)

        T_COUNTRY_COR_vs_night_mean (:,JLEVEL,JCOUNTRY) = ZRSTRHBIAS_BODY(JBODY+ILEVEL,13:17)
        RH_COUNTRY_COR_vs_night_mean(:,JLEVEL,JCOUNTRY) = ZRSTRHBIAS_BODY(JBODY+ILEVEL,18:22)

        T_COUNTRY_COR_vs_day_mean   (:,JLEVEL,JCOUNTRY) = ZRSTRHBIAS_BODY(JBODY+ILEVEL,23:27)
        RH_COUNTRY_COR_vs_day_mean  (:,JLEVEL,JCOUNTRY) = ZRSTRHBIAS_BODY(JBODY+ILEVEL,28:32)


      ENDDO LEVEL_LOOP_1

      IF(LLPRINT) THEN
        WRITE(NULOUT,'('' T and RH BIAS vs all mean '')')
        WRITE(NULOUT,'(''    P                           T                                               RH(%)'')')
        DO jpr = 1 , NO_TRH_BIAS_LEVELS
          WRITE(NULOUT,'('' '',F8.1,1X,5(F8.2,1X),4x,5(F8.2,1X))') &
                      & R_COUNTRY_LEV               (       jpr,JCOUNTRY),&
                      &(T_COUNTRY_COR_vs_all_mean   (JBCORP,Jpr,JCOUNTRY)          ,JBCORP=1,NO_TRH_BIAS_CORRS),&
                      &(RH_COUNTRY_COR_vs_all_mean  (JBCORP,Jpr,JCOUNTRY)*100._JPRD,JBCORP=1,NO_TRH_BIAS_CORRS)
        enddo
        CALL FLUSH(NULOUT)
        WRITE(NULOUT,'('' T and RH BIAS vs night mean '')')
        WRITE(NULOUT,'(''    P                           T                                               RH(%)'')')
        DO jpr = 1 , NO_TRH_BIAS_LEVELS
          WRITE(NULOUT,'('' '',F8.1,1X,5(F8.2,1X),4x,5(F8.2,1X))') &
                      & R_COUNTRY_LEV               (       jpr,JCOUNTRY),&
                      &(T_COUNTRY_COR_vs_night_mean (JBCORP,jpr,JCOUNTRY)          ,JBCORP=1,NO_TRH_BIAS_CORRS),&
                      &(RH_COUNTRY_COR_vs_night_mean(JBCORP,jpr,JCOUNTRY)*100._JPRD,JBCORP=1,NO_TRH_BIAS_CORRS)
        enddo
        CALL FLUSH(NULOUT)
        WRITE(NULOUT,'('' T and RH BIAS vs day mean '')')
        WRITE(NULOUT,'(''    P                           T                                               RH(%)'')')
        DO jpr = 1 , NO_TRH_BIAS_LEVELS
          WRITE(NULOUT,'('' '',F8.1,1X,5(F8.2,1X),4x,5(F8.2,1X))') &
                      & R_COUNTRY_LEV               (       Jpr,JCOUNTRY),&
                      &(T_COUNTRY_COR_vs_day_mean   (JBCORP,Jpr,JCOUNTRY)          ,JBCORP=1,NO_TRH_BIAS_CORRS),&
                      &(RH_COUNTRY_COR_vs_day_mean  (JBCORP,Jpr,JCOUNTRY)*100._JPRD,JBCORP=1,NO_TRH_BIAS_CORRS)
        enddo
        CALL FLUSH(NULOUT)
      ENDIF

    ENDDO BODY_LOOP_1

  ENDDO COUNTRY_LOOP

!ENDDO COUNTRY_POOLS_LOOP

!*          1.4         DEALOCATE

DEALLOCATE(ZRSTRHBIAS_HDR)
DEALLOCATE(IRSTRHBIAS_HDR)
DEALLOCATE(ZRSTRHBIAS_BODY)
DEALLOCATE(ILNKBH2BB)

!*          1.5         CLOSE DB


IC            = ODB_CLOSE(IH)

!*          1.6         CHANGE (LOCALLY) MISSING IND TO 0

COUNTRY_CHANGE_LOOP: DO JCOUNTRY = 1 ,  NO_TRH_BIAS_COUNTRIES
  COUNTRY_LEVEL_CHANGE_LOOP: do jlevel = 1, NO_TRH_BIAS_LEVELS
    COUNTRY_CORRECTION_CHANGE_LOOP: DO JBCOR = 1, NO_TRH_BIAS_CORRS

      IF(T_COUNTRY_COR_vs_all_mean   (JBCOR,jlevel,JCOUNTRY) == rmdi) THEN
        T_COUNTRY_COR_vs_all_mean   (JBCOR,jlevel,JCOUNTRY) = 0._JPRD
      endif

      IF(T_COUNTRY_COR_vs_night_mean (JBCOR,jlevel,JCOUNTRY) == rmdi) THEN
        T_COUNTRY_COR_vs_night_mean (JBCOR,jlevel,JCOUNTRY) = 0._JPRD
      endif

      IF(T_COUNTRY_COR_vs_day_mean   (JBCOR,jlevel,JCOUNTRY) == rmdi) THEN
        T_COUNTRY_COR_vs_day_mean   (JBCOR,jlevel,JCOUNTRY) = 0._JPRD
      endif

      IF(RH_COUNTRY_COR_vs_all_mean  (JBCOR,jlevel,JCOUNTRY) == rmdi) THEN
        RH_COUNTRY_COR_vs_all_mean  (JBCOR,jlevel,JCOUNTRY) = 0._JPRD
      endif

      IF(RH_COUNTRY_COR_vs_night_mean(JBCOR,jlevel,JCOUNTRY) == rmdi) THEN
        RH_COUNTRY_COR_vs_night_mean(JBCOR,jlevel,JCOUNTRY) = 0._JPRD
      endif

      IF(RH_COUNTRY_COR_vs_day_mean  (JBCOR,jlevel,JCOUNTRY) == rmdi) THEN
        RH_COUNTRY_COR_vs_day_mean  (JBCOR,jlevel,JCOUNTRY) = 0._JPRD
      endif

    ENDDO COUNTRY_CORRECTION_CHANGE_LOOP
  ENDDO COUNTRY_LEVEL_CHANGE_LOOP
ENDDO COUNTRY_CHANGE_LOOP
!
!
!  -------------------------------------------------------------------

!        2.     SONDE TYPE WIDE RIDIOSONDE T/RH BIAS CORRECTION DATA BASE
!               ---------------------------------------------------------


WRITE(NULOUT,'('' SONDE TYPE WIDE RIDIOSONDE T and RH BIAS DATA BASE '')')
CALL FLUSH(NULOUT)

!*          2.0         PRESET

IPOOLS          = 0
CLODBNAME       = 'SONDETYPERSTRHBIAS'

!*          2.1         OPEN DB (ODB LOOKALIKE)

IH              = ODB_OPEN(CLODBNAME,'READONLY',IPOOLS)


!*          2.2         SETUP VIEWS

CLVIEW1         = 'sondetyperstrhhdr'
CLVIEW2         = 'sondetyperstrhbody'

IC              = ODB_ADDVIEW(IH,CLVIEW1)
IC              = ODB_ADDVIEW(IH,CLVIEW2)

!*          2.3         LOOP OVER POOLS (1 POOL ONLY)

WRITE(NULOUT,'('' NO. OF POOLS: '',I10)') IPOOLS
CALL FLUSH(NULOUT)

!SONDE_TYPE_POOLS_LOOP: do jpool = 1 , ipools
! ipool = jpool

!*          1.3.0       ONLY USE YEARLY BIAS (POOL 13)

  ipool = 13
  WRITE(NULOUT,'('' PROCESSING POOL NO.: '',I10)') ipool
  CALL FLUSH(NULOUT)

!*          2.3.1       VIEW1 SELECT/ALLOCATE/GET

  IC               = ODB_SELECT(IH,CLVIEW1,INO_HEADER_ROWS,INO_HEADER_COLS,REPLICATE_PE=-1,poolno=ipool)
  ALLOCATE(ZRSTRHBIAS_HDR(INO_HEADER_ROWS, 0:INO_HEADER_COLS))
  IC               = ODB_GET   (IH,CLVIEW1,ZRSTRHBIAS_HDR ,INO_HEADER_ROWS,poolno=ipool)
  NO_TRH_BIAS_SONDES = INO_HEADER_ROWS
  WRITE(NULOUT,'('' INO_HEADER_ROWS   : '',I10)') INO_HEADER_ROWS
  WRITE(NULOUT,'('' INO_HEADER_COLS   : '',I10)') INO_HEADER_COLS
  WRITE(NULOUT,'('' NO_TRH_BIAS_SONDES: '',I10)') NO_TRH_BIAS_SONDES
  CALL FLUSH(NULOUT)

  ALLOCATE(M_SONDE_SQN (NO_TRH_BIAS_SONDES))
  ALLOCATE(M_SONDE_CODE(NO_TRH_BIAS_SONDES))
  ALLOCATE(C_SONDE_NAME(NO_TRH_BIAS_SONDES))

!*          2.3.2       VIEW2 SELECT/ALLOCATE/GET

  IC               = ODB_SELECT(IH,CLVIEW2,INO_BODY_ROWS,INO_BODY_COLS,REPLICATE_PE=-1,poolno=ipool)
  ALLOCATE(ZRSTRHBIAS_BODY(INO_BODY_ROWS,0:INO_BODY_COLS))
  IC               = ODB_GET   (IH,CLVIEW2,ZRSTRHBIAS_BODY,INO_BODY_ROWS,poolno=ipool)

  NO_TRH_BIAS_LEVELS = INO_BODY_ROWS/INO_HEADER_ROWS
! NO_TRH_BIAS_CORRS  = ((INO_BODY_COLS-2)/2)/(3+3)
  NO_TRH_BIAS_CORRS  = ((INO_BODY_COLS-2)/2)/(3  )
  WRITE(NULOUT,'('' INO_BODY_ROWS     : '',I10)') INO_BODY_ROWS
  WRITE(NULOUT,'('' INO_BODY_COLS     : '',I10)') INO_BODY_COLS
  WRITE(NULOUT,'('' NO_TRH_BIAS_LEVELS: '',I10)') NO_TRH_BIAS_LEVELS
  WRITE(NULOUT,'('' NO_TRH_BIAS_CORRS : '',I10)') NO_TRH_BIAS_CORRS
  CALL FLUSH(NULOUT)
  ALLOCATE(R_SONDE_LEV                   (                  NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_SONDES))
  ALLOCATE(R_REF_SONDE_LEV               (                  NO_TRH_BIAS_LEVELS                   ))
  ALLOCATE( T_SONDE_COR_vs_all_mean      (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_SONDES))
  ALLOCATE( T_SONDE_COR_vs_day_mean      (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_SONDES))
  ALLOCATE( T_SONDE_COR_vs_night_mean    (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_SONDES))
  ALLOCATE( T_REF_SONDE_COR_vs_all_mean  (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS                   ))
  ALLOCATE( T_REF_SONDE_COR_vs_day_mean  (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS                   ))
  ALLOCATE( T_REF_SONDE_COR_vs_night_mean(NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS                   ))
  ALLOCATE(RH_SONDE_COR_vs_all_mean      (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_SONDES))
  ALLOCATE(RH_SONDE_COR_vs_day_mean      (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_SONDES))
  ALLOCATE(RH_SONDE_COR_vs_night_mean    (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS,NO_TRH_BIAS_SONDES))
  ALLOCATE(RH_REF_SONDE_COR_vs_all_mean  (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS                   ))
  ALLOCATE(RH_REF_SONDE_COR_vs_day_mean  (NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS                   ))
  ALLOCATE(RH_REF_SONDE_COR_vs_night_mean(NO_TRH_BIAS_CORRS,NO_TRH_BIAS_LEVELS                   ))


!*          2.3.3       VIEW1/VIEW2 CANCEL/SWAPOUT

  IC      = ODB_CANCEL   (IH,CLVIEW1,poolno=ipool)
  IC      = ODB_CANCEL   (IH,CLVIEW2,poolno=ipool)

  IC      = ODB_SWAPOUT  (IH, '*'   ,poolno=ipool)
  IC      = ODB_SWAPOUT  (IH, '*'   ,poolno=ipool)


!*          2.3.3       ALLOCATE LINK/INTEGER(HEADER) ARRAY

  ALLOCATE(ILNKBH2BB     (NO_TRH_BIAS_SONDES+1))
  ALLOCATE(IRSTRHBIAS_HDR(NO_TRH_BIAS_SONDES  ))

!*          2.3.3       LINK

  ISTART_COL = 1
  IRSTRHBIAS_HDR(:) = ZRSTRHBIAS_HDR(:,12)
  CALL LNKDB2(1, &
             &IRSTRHBIAS_HDR,NO_TRH_BIAS_SONDES,NO_TRH_BIAS_SONDES,ISTART_COL, 1, &
             &1, ILNKBH2BB)

!*          2.3.4       LOOP OVER ROWS/SONDES

  SONDE_LOOP: DO JSONDE  =  1 , NO_TRH_BIAS_SONDES

    M_SONDE_SQN (JSONDE) = ZRSTRHBIAS_HDR(JSONDE, 1)
    M_SONDE_CODE(JSONDE) = ZRSTRHBIAS_HDR(JSONDE, 2)

    WRITE(C_SONDE_NAME(JSONDE)( 1: 8),'(A8)') ZRSTRHBIAS_HDR(JSONDE, 3)
    WRITE(C_SONDE_NAME(JSONDE)( 9:16),'(A8)') ZRSTRHBIAS_HDR(JSONDE, 4)
    WRITE(C_SONDE_NAME(JSONDE)(17:24),'(A8)') ZRSTRHBIAS_HDR(JSONDE, 5)
    WRITE(C_SONDE_NAME(JSONDE)(25:32),'(A8)') ZRSTRHBIAS_HDR(JSONDE, 6)
    WRITE(C_SONDE_NAME(JSONDE)(33:40),'(A8)') ZRSTRHBIAS_HDR(JSONDE, 7)
    WRITE(C_SONDE_NAME(JSONDE)(41:48),'(A8)') ZRSTRHBIAS_HDR(JSONDE, 8)
    WRITE(C_SONDE_NAME(JSONDE)(49:56),'(A8)') ZRSTRHBIAS_HDR(JSONDE, 9)
    WRITE(C_SONDE_NAME(JSONDE)(57:64),'(A8)') ZRSTRHBIAS_HDR(JSONDE,10)

    IF(LLPRINT) THEN
      WRITE(NULOUT,'('' '')')
      WRITE(NULOUT,'('' SONDE_TYPE INFO: '',I5,X,I4,1x,i4,x,A)') JSONDE,&
       & M_SONDE_SQN(JSONDE),M_SONDE_CODE(JSONDE),trim(C_SONDE_NAME(JSONDE))
      CALL FLUSH(NULOUT)
    ENDIF

!*          2.3.5       LOOP OVER BODY ENTRIES

    BODY_LOOP_2: DO JBODY = ILNKBH2BB(JSONDE),ILNKBH2BB(JSONDE+1)-1,NO_TRH_BIAS_LEVELS

!*          2.3.6       LOOP OVER LEVELS

      LEVEL_LOOP_2: DO JLEVEL = 1 , NO_TRH_BIAS_LEVELS

!*          2.3.6.2     STORE PRESSURE

        ILEVEL = JLEVEL-1
        R_SONDE_LEV(JLEVEL,JSONDE) = ZRSTRHBIAS_BODY(JBODY+ILEVEL, 2)

!*          2.3.6.3     COPY BIAS CORRECTIONS

        T_SONDE_COR_vs_all_mean   (:,JLEVEL,JSONDE) = ZRSTRHBIAS_BODY(JBODY+ILEVEL, 3: 7)
        RH_SONDE_COR_vs_all_mean  (:,JLEVEL,JSONDE) = ZRSTRHBIAS_BODY(JBODY+ILEVEL, 8:12)

        T_SONDE_COR_vs_night_mean (:,JLEVEL,JSONDE) = ZRSTRHBIAS_BODY(JBODY+ILEVEL,13:17)
        RH_SONDE_COR_vs_night_mean(:,JLEVEL,JSONDE) = ZRSTRHBIAS_BODY(JBODY+ILEVEL,18:22)

        T_SONDE_COR_vs_day_mean   (:,JLEVEL,JSONDE) = ZRSTRHBIAS_BODY(JBODY+ILEVEL,23:27)
        RH_SONDE_COR_vs_day_mean  (:,JLEVEL,JSONDE) = ZRSTRHBIAS_BODY(JBODY+ILEVEL,28:32)


      ENDDO LEVEL_LOOP_2

    ENDDO BODY_LOOP_2

    IF(L_T_REF_SONDE_BIAS_ADJUST) THEN
      IF(     M_SONDE_CODE(JSONDE)  ==      N_T_REF_SONDE_CODE      .AND.&
        &trim(C_SONDE_NAME(JSONDE)) == trim(C_T_REF_SONDE_NAME)           ) THEN
        WRITE(NULOUT,'('' T REF SONDE FOUND: '',A,x,i5)') trim(C_T_REF_SONDE_NAME),N_T_REF_SONDE_CODE
        R_REF_SONDE_LEV                = R_SONDE_LEV               (  :,JSONDE)
        T_REF_SONDE_COR_vs_all_mean    = T_SONDE_COR_vs_all_mean   (:,:,JSONDE)
        T_REF_SONDE_COR_vs_day_mean    = T_SONDE_COR_vs_day_mean   (:,:,JSONDE)
        T_REF_SONDE_COR_vs_night_mean  = T_SONDE_COR_vs_night_mean (:,:,JSONDE)
      ENDIF
    ENDIF

    IF(L_RH_REF_SONDE_BIAS_ADJUST) THEN
      IF(     M_SONDE_CODE(JSONDE)  ==      N_RH_REF_SONDE_CODE      .AND.&
        &trim(C_SONDE_NAME(JSONDE)) == trim(C_RH_REF_SONDE_NAME)           ) THEN
        WRITE(NULOUT,'('' RH REF SONDE FOUND: '',A,x,i5)') trim(C_RH_REF_SONDE_NAME),N_RH_REF_SONDE_CODE
        R_REF_SONDE_LEV                = R_SONDE_LEV               (  :,JSONDE)
        RH_REF_SONDE_COR_vs_all_mean   = RH_SONDE_COR_vs_all_mean  (:,:,JSONDE)
        RH_REF_SONDE_COR_vs_day_mean   = RH_SONDE_COR_vs_day_mean  (:,:,JSONDE)
        RH_REF_SONDE_COR_vs_night_mean = RH_SONDE_COR_vs_night_mean(:,:,JSONDE)
      ENDIF
    ENDIF

    IF(LLPRINT) THEN
      WRITE(NULOUT,'('' ORIGINAL T and RH BIAS vs all mean '')')
      WRITE(NULOUT,'(''    P                           T                                               RH(%)'')')
      DO jpr = 1 , NO_TRH_BIAS_LEVELS
        WRITE(NULOUT,'('' '',F8.1,1X,5(F8.2,1X),4x,5(F8.2,1X))') &
                    & R_SONDE_LEV               (       jpr,JSONDE),&
                    &(T_SONDE_COR_vs_all_mean   (JBCORP,jpr,JSONDE)          ,JBCORP=1,NO_TRH_BIAS_CORRS),&
                    &(RH_SONDE_COR_vs_all_mean  (JBCORP,jpr,JSONDE)*100._JPRD,JBCORP=1,NO_TRH_BIAS_CORRS)
      enddo
      WRITE(NULOUT,'('' ORIGINAL T and RH BIAS vs night mean '')')
      WRITE(NULOUT,'(''    P                           T                                               RH(%)'')')
      DO jpr = 1 , NO_TRH_BIAS_LEVELS
        WRITE(NULOUT,'('' '',F8.1,1X,5(F8.2,1X),4x,5(F8.2,1X))') &
                    & R_SONDE_LEV               (       jpr,JSONDE),&
                    &(T_SONDE_COR_vs_night_mean (JBCORP,jpr,JSONDE)          ,JBCORP=1,NO_TRH_BIAS_CORRS),&
                    &(RH_SONDE_COR_vs_night_mean(JBCORP,jpr,JSONDE)*100._JPRD,JBCORP=1,NO_TRH_BIAS_CORRS)
      enddo
      WRITE(NULOUT,'('' ORIGINAL T and RH BIAS vs day mean '')')
      WRITE(NULOUT,'(''    P                           T                                               RH(%)'')')
      DO jpr = 1 , NO_TRH_BIAS_LEVELS
        WRITE(NULOUT,'('' '',F8.1,1X,5(F8.2,1X),4x,5(F8.2,1X))') &
                    & R_SONDE_LEV               (       jpr,JSONDE),&
                    &(T_SONDE_COR_vs_day_mean   (JBCORP,jpr,JSONDE)          ,JBCORP=1,NO_TRH_BIAS_CORRS),&
                    &(RH_SONDE_COR_vs_day_mean  (JBCORP,jpr,JSONDE)*100._JPRD,JBCORP=1,NO_TRH_BIAS_CORRS)
      enddo
      CALL FLUSH(NULOUT)
    ENDIF

  ENDDO SONDE_LOOP

!ENDDO SONDE_TYPE_POOLS_LOOP

!*          2.4         DEALOCATE

DEALLOCATE(ZRSTRHBIAS_HDR)
DEALLOCATE(IRSTRHBIAS_HDR)
DEALLOCATE(ZRSTRHBIAS_BODY)
DEALLOCATE(ILNKBH2BB)

!*          2.5         CLOSE DB

IC            = ODB_CLOSE(IH)

!*          2.6         REF SONDE BIAS ADJUST

IF(L_T_REF_SONDE_BIAS_ADJUST .OR. L_RH_REF_SONDE_BIAS_ADJUST ) THEN

  WRITE(NULOUT,'(''0REF SONDE BIAS ADJUSTMENT: '',L1,X,L1)') L_T_REF_SONDE_BIAS_ADJUST, L_RH_REF_SONDE_BIAS_ADJUST
  CALL FLUSH(NULOUT)

  SONDE_ADJ_LOOP: DO JSONDE = 1 ,  NO_TRH_BIAS_SONDES

    level_adj_loop: do jlevel = 1, NO_TRH_BIAS_LEVELS

      CORRECTION_ADJ_LOOP: DO JBCOR = 1, NO_TRH_BIAS_CORRS-1

        IF(L_T_REF_SONDE_BIAS_ADJUST) THEN

!         all mean

          IF(T_SONDE_COR_vs_all_mean      (            JBCOR,jlevel,JSONDE) /= rmdi .and.&
            &T_SONDE_COR_vs_all_mean      (NO_TRH_BIAS_CORRS,jlevel,JSONDE) /= rmdi .and.&
            &T_REF_SONDE_COR_vs_all_mean  (NO_TRH_BIAS_CORRS,jlevel       ) /= rmdi       ) THEN


            B  = T_SONDE_COR_vs_all_mean      (            JBCOR,jlevel,JSONDE)
            XM = T_SONDE_COR_vs_all_mean      (NO_TRH_BIAS_CORRS,jlevel,JSONDE)
            YM = T_REF_SONDE_COR_vs_all_mean  (NO_TRH_BIAS_CORRS,jlevel       )
            X  = B + XM

            T_SONDE_COR_vs_all_mean  (JBCOR,jlevel,JSONDE) = (X-XM) + (XM-YM)

          ENDIF

!         night mean

          IF(T_SONDE_COR_vs_night_mean    (            JBCOR,jlevel,JSONDE) /= rmdi .and.&
            &T_SONDE_COR_vs_night_mean    (NO_TRH_BIAS_CORRS,jlevel,JSONDE) /= rmdi .and.&
            &T_REF_SONDE_COR_vs_night_mean(NO_TRH_BIAS_CORRS,jlevel       ) /= rmdi       ) THEN


            B  = T_SONDE_COR_vs_night_mean    (            JBCOR,jlevel,JSONDE)
            XM = T_SONDE_COR_vs_night_mean    (NO_TRH_BIAS_CORRS,jlevel,JSONDE)
            YM = T_REF_SONDE_COR_vs_night_mean(NO_TRH_BIAS_CORRS,jlevel       )
            X  = B + XM

            T_SONDE_COR_vs_night_mean(JBCOR,jlevel,JSONDE)  = (X-XM) + (XM-YM)

          ENDIF

!         day mean

          IF(T_SONDE_COR_vs_day_mean      (            JBCOR,jlevel,JSONDE) /= rmdi .and.&
            &T_SONDE_COR_vs_day_mean      (NO_TRH_BIAS_CORRS,jlevel,JSONDE) /= rmdi .and.&
            &T_REF_SONDE_COR_vs_day_mean  (NO_TRH_BIAS_CORRS,jlevel       ) /= rmdi       ) THEN

            B  = T_SONDE_COR_vs_day_mean      (            JBCOR,jlevel,JSONDE)
            XM = T_SONDE_COR_vs_day_mean      (NO_TRH_BIAS_CORRS,jlevel,JSONDE)
            YM = T_REF_SONDE_COR_vs_day_mean  (NO_TRH_BIAS_CORRS,jlevel       )
            X  = B + XM

            T_SONDE_COR_vs_day_mean  (JBCOR,jlevel,JSONDE)  = (X-XM) + (XM-YM)

          ENDIF
        ENDIF

        IF(L_RH_REF_SONDE_BIAS_ADJUST) THEN

!         all mean

          IF(RH_SONDE_COR_vs_all_mean      (            JBCOR,jlevel,JSONDE) /= rmdi .and.&
            &RH_SONDE_COR_vs_all_mean      (NO_TRH_BIAS_CORRS,jlevel,JSONDE) /= rmdi .and.&
            &RH_REF_SONDE_COR_vs_all_mean  (NO_TRH_BIAS_CORRS,jlevel       ) /= rmdi       ) THEN

            B  = RH_SONDE_COR_vs_all_mean      (            JBCOR,jlevel,JSONDE)
            XM = RH_SONDE_COR_vs_all_mean      (NO_TRH_BIAS_CORRS,jlevel,JSONDE)
            YM = RH_REF_SONDE_COR_vs_all_mean  (NO_TRH_BIAS_CORRS,jlevel       )
            X  = B + XM

            RH_SONDE_COR_vs_all_mean    (JBCOR,jlevel,JSONDE) = (X-XM) + (XM-YM)

          ENDIF

!          night  mean

          IF(RH_SONDE_COR_vs_night_mean    (            JBCOR,jlevel,JSONDE) /= rmdi .and.&
            &RH_SONDE_COR_vs_night_mean    (NO_TRH_BIAS_CORRS,jlevel,JSONDE) /= rmdi .and.&
            &RH_REF_SONDE_COR_vs_night_mean(NO_TRH_BIAS_CORRS,jlevel       ) /= rmdi       ) THEN

            B  = RH_SONDE_COR_vs_night_mean    (            JBCOR,jlevel,JSONDE)
            XM = RH_SONDE_COR_vs_night_mean    (NO_TRH_BIAS_CORRS,jlevel,JSONDE)
            YM = RH_REF_SONDE_COR_vs_night_mean(NO_TRH_BIAS_CORRS,jlevel       )
            X  = B + XM

            RH_SONDE_COR_vs_night_mean    (JBCOR,jlevel,JSONDE) = (X-XM) + (XM-YM)

          ENDIF

!         day  mean

          IF(RH_SONDE_COR_vs_day_mean      (            JBCOR,jlevel,JSONDE) /= rmdi .and.&
            &RH_SONDE_COR_vs_day_mean      (NO_TRH_BIAS_CORRS,jlevel,JSONDE) /= rmdi .and.&
            &RH_REF_SONDE_COR_vs_day_mean  (NO_TRH_BIAS_CORRS,jlevel       ) /= rmdi       ) THEN

            B  = RH_SONDE_COR_vs_day_mean    (            JBCOR,jlevel,JSONDE)
            XM = RH_SONDE_COR_vs_day_mean    (NO_TRH_BIAS_CORRS,jlevel,JSONDE)
            YM = RH_REF_SONDE_COR_vs_day_mean(NO_TRH_BIAS_CORRS,jlevel       )
            X  = B + XM

            RH_SONDE_COR_vs_day_mean    (JBCOR,jlevel,JSONDE) = (X-XM) + (XM-YM)

          ENDIF
        ENDIF

      ENDDO CORRECTION_ADJ_LOOP
    ENDDO level_adj_loop

    IF(LLPRINT) THEN
      WRITE(NULOUT,'('' '')')
      WRITE(NULOUT,'('' SONDE_TYPE INFO: '',I5,X,I4,1x,i4,x,A)') JSONDE,&
       & M_SONDE_SQN(JSONDE),M_SONDE_CODE(JSONDE),trim(C_SONDE_NAME(JSONDE))
      CALL FLUSH(NULOUT)
      WRITE(NULOUT,'('' ADJUSTED T and RH BIAS vs all mean '')')
      WRITE(NULOUT,'(''    P                           T                                               RH(%)'')')
      DO jpr = 1 , NO_TRH_BIAS_LEVELS
        WRITE(NULOUT,'('' '',F8.1,1X,5(F8.2,1X),4x,5(F8.2,1X))') &
                    & R_SONDE_LEV               (       jpr,JSONDE),&
                    &(T_SONDE_COR_vs_all_mean   (JBCORP,jpr,JSONDE)          ,JBCORP=1,NO_TRH_BIAS_CORRS),&
                    &(RH_SONDE_COR_vs_all_mean  (JBCORP,jpr,JSONDE)*100._JPRD,JBCORP=1,NO_TRH_BIAS_CORRS)
      enddo
      WRITE(NULOUT,'('' ADJUSTED T and RH BIAS vs night mean '')')
      WRITE(NULOUT,'(''    P                           T                                               RH(%)'')')
      DO jpr = 1 , NO_TRH_BIAS_LEVELS
        WRITE(NULOUT,'('' '',F8.1,1X,5(F8.2,1X),4x,5(F8.2,1X))') &
                    & R_SONDE_LEV               (       jpr,JSONDE),&
                    &(T_SONDE_COR_vs_night_mean (JBCORP,jpr,JSONDE)          ,JBCORP=1,NO_TRH_BIAS_CORRS),&
                    &(RH_SONDE_COR_vs_night_mean(JBCORP,jpr,JSONDE)*100._JPRD,JBCORP=1,NO_TRH_BIAS_CORRS)
      enddo
      WRITE(NULOUT,'('' ADJUSTED T and RH BIAS vs day mean '')')
      WRITE(NULOUT,'(''    P                           T                                               RH(%)'')')
      DO jpr = 1 , NO_TRH_BIAS_LEVELS
        WRITE(NULOUT,'('' '',F8.1,1X,5(F8.2,1X),4x,5(F8.2,1X))') &
                    & R_SONDE_LEV               (       jpr,JSONDE),&
                    &(T_SONDE_COR_vs_day_mean   (JBCORP,jpr,JSONDE)          ,JBCORP=1,NO_TRH_BIAS_CORRS),&
                    &(RH_SONDE_COR_vs_day_mean  (JBCORP,jpr,JSONDE)*100._JPRD,JBCORP=1,NO_TRH_BIAS_CORRS)
      enddo
      CALL FLUSH(NULOUT)
    ENDIF

  ENDDO SONDE_ADJ_LOOP

eNDIF

!*          2.7         CHANGE (LOCALLY) MISSING IND TO 0

SONDE_CHANGE_LOOP: DO JSONDE = 1 ,  NO_TRH_BIAS_SONDES
  LEVEL_CHANGE_LOOP: do jlevel = 1, NO_TRH_BIAS_LEVELS
    CORRECTION_CHANGE_LOOP: DO JBCOR = 1, NO_TRH_BIAS_CORRS

      IF(T_SONDE_COR_vs_all_mean   (JBCOR,jlevel,JSONDE) == rmdi) THEN
        T_SONDE_COR_vs_all_mean   (JBCOR,jlevel,JSONDE) = 0._JPRD
      endif

      IF(T_SONDE_COR_vs_night_mean (JBCOR,jlevel,JSONDE) == rmdi) THEN
        T_SONDE_COR_vs_night_mean (JBCOR,jlevel,JSONDE) = 0._JPRD
      endif

      IF(T_SONDE_COR_vs_day_mean   (JBCOR,jlevel,JSONDE) == rmdi) THEN
        T_SONDE_COR_vs_day_mean   (JBCOR,jlevel,JSONDE) = 0._JPRD
      endif

      IF(RH_SONDE_COR_vs_all_mean  (JBCOR,jlevel,JSONDE) == rmdi) THEN
        RH_SONDE_COR_vs_all_mean  (JBCOR,jlevel,JSONDE) = 0._JPRD
      endif

      IF(RH_SONDE_COR_vs_night_mean(JBCOR,jlevel,JSONDE) == rmdi) THEN
        RH_SONDE_COR_vs_night_mean(JBCOR,jlevel,JSONDE) = 0._JPRD
      endif

      IF(RH_SONDE_COR_vs_day_mean  (JBCOR,jlevel,JSONDE) == rmdi) THEN
        RH_SONDE_COR_vs_day_mean  (JBCOR,jlevel,JSONDE) = 0._JPRD
      endif

    ENDDO CORRECTION_CHANGE_LOOP
  ENDDO LEVEL_CHANGE_LOOP
ENDDO SONDE_CHANGE_LOOP





!  -------------------------------------------------------------------

!        3.     RETURN
!               ------

WRITE(NULOUT,'(''0GET_NEW_RS_TRH_BIAS; END '')')
CALL FLUSH(NULOUT)
IF (LHOOK) CALL DR_HOOK('GET_NEW_RS_TRH_BIAS',1,ZHOOK_HANDLE)
RETURN
END SUBROUTINE GET_NEW_RS_TRH_BIAS

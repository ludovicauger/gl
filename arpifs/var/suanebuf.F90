SUBROUTINE SUANEBUF

!**** *SUANEBUF*  Initialize gridpoint buffers for analysis errors

!     Purpose.
!     -------
!           Initialize YOMANEB  the module that contains the
!           gridpoint buffers for analysis errors

!     Interface.
!     ---------
!        *CALL*  *SUANEUFB*

!        Explicit arguments : None
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     GRIDPOINT_BUFFERS_MIX::ALLOCATE_GRIDPOINT_BUFFER  

!     Author.
!     ------
!        Mike Fisher  * ECMWF *
!        Original  : 2012-03-29 (moved from susc2b)

!     Modifications.
!     -------------
!      A.Inness      24-Jan-2013 Add CHEM fields
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOM_YGFL , ONLY : YGFL
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LECMWF
USE YOMLUN   , ONLY : NULOUT
USE YOMANEB  , ONLY : ANEBUF    ,NANEBU   ,NANEBV   ,NANEBZ   ,NANEBR  ,&
 & NANEBQ   ,NANEBT   ,NANEBDIV ,NANEBVO  ,NANEBO3  ,NANEBSP  ,&
 & NANEBRAD ,NANEBTCW ,NANEVARS ,&
 & NANEBRH2 ,NANEBU10 ,NANEBV10 ,NANEBT2  ,NANEBTO3 ,&
 & NANERADS ,NANERADL ,NANEBGHG ,NANEBAERO ,NANEBCHEM
USE YOMVAR   , ONLY : NBGVECS  ,NOANEF   ,LAVCGL   ,LBGOBS
USE GRIDPOINT_BUFFERS_MIX , ONLY : ALLOCATE_GRIDPOINT_BUFFER  
USE YOMJG    , ONLY : JB_STRUCT
USE YOMGRIB  , ONLY : NGRBO3, NGRBAERLG

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IU, JL,ICHEM

LOGICAL :: LLP, LLO3, LLAERO

INTEGER(KIND=JPIM) :: IANEINDEX
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUANEBUF',0,ZHOOK_HANDLE)
ASSOCIATE(NCHEM=>YGFL%NCHEM, NCHEM_ASSIM=>YGFL%NCHEM_ASSIM, NGHG=>YGFL%NGHG, &
 & YCHEM=>YGFL%YCHEM, YGHG=>YGFL%YGHG, &
 & NFLEVG=>YRDIMV%NFLEVG)

!    -------------------------------------------------------------------

LLP = NPRINTLEV >= 1
IU = NULOUT

IF (JB_STRUCT%CONFIG%N_SPJB_VARS > 0) THEN
  LLO3 = ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBO3)
ELSE
  LLO3 = .FALSE.
ENDIF

! BEN
IF (JB_STRUCT%CONFIG%N_SPJB_VARS > 0) THEN
  LLAERO = ANY(JB_STRUCT%SPJB_VARS_INFO(:)%IGRIBCODE==NGRBAERLG)  !BEN- This grib code is used in both
                                                                  !     formulations
ELSE
  LLAERO = .FALSE.
ENDIF

IF (LAVCGL .OR. NBGVECS > 0) THEN
  NANEBU   = 0
  NANEBV   = NFLEVG
  NANEBZ   = NFLEVG*2
  NANEBQ   = NFLEVG*3
  NANEBT   = NFLEVG*4
  NANEBDIV = NFLEVG*5
  NANEBVO  = NFLEVG*6
  NANEBSP  = NFLEVG*7
  NANEBR   = -1
  NANEBO3  = -1
  NANEBTO3 = -1
  NANEBRAD = -1
  NANEBTCW = -1
  NANEBRH2 = -1
  NANEBU10 = -1
  NANEBV10 = -1
  NANEBT2  = -1
  NANEBGHG(:)  = -1
  NANEBAERO(:)  = -1
  NANEBCHEM(:)  = -1
  NANEVARS = 8

  IF (LLO3) THEN
    NANEBO3  = NFLEVG*7
    NANEBSP  = NFLEVG*8
    NANEVARS = 9
  ENDIF

  IF (NGHG > 0) THEN
    IANEINDEX=NANEBSP
    DO JL=1,NGHG
      IF (YGHG(JL)%LGP) THEN
        NANEBGHG(JL)  = IANEINDEX
        IANEINDEX=IANEINDEX+NFLEVG
        NANEVARS  = NANEVARS+1
      ENDIF
    ENDDO
    NANEBSP   = NANEBSP+NGHG*NFLEVG
  ENDIF

  IF (NCHEM > 0) THEN
    IANEINDEX=NANEBSP
    ICHEM=0
    DO JL=1,NCHEM
      IF (YCHEM(JL)%LGP.AND.YCHEM(JL)%LASSIM) THEN
        ICHEM=ICHEM+1
        NANEBCHEM(ICHEM)  = IANEINDEX
        IANEINDEX=IANEINDEX+NFLEVG
        NANEVARS  = NANEVARS+1
      ENDIF
    ENDDO
    IF(ICHEM /= NCHEM_ASSIM) THEN
      CALL ABOR1 ('SUANEBUF: Wrong number of CHEM fields, ICHEM/=NCHEM_ASSIM')
    ENDIF 
    NANEBSP   = NANEBSP+NCHEM_ASSIM*NFLEVG
  ENDIF

  IF (LLAERO) THEN
    IANEINDEX=NANEBSP
    DO JL=1,JB_STRUCT%JB_DATA%NAEROCV
        NANEBAERO(JL)  = IANEINDEX
        IANEINDEX=IANEINDEX+NFLEVG
        NANEVARS  = NANEVARS+1
    ENDDO
    NANEBSP   = NANEBSP+JB_STRUCT%JB_DATA%NAEROCV*NFLEVG
  ENDIF


  !    -------------------------------------------------------------------

  IF(LBGOBS) THEN
    IF(LECMWF) THEN
      NANERADS = 48
      ALLOCATE(NANERADL(NANERADS))
      IF(LLP) WRITE(IU,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') &
                &   'NANERADL ',SIZE(NANERADL),SHAPE(NANERADL)
      NANERADL=&
       & (/    1, 2, 3, 4, 5, 6, 7, 8, 9,10,&
       & 11,12,13,14,15,&
       & 22,23,24,25,26,27,28,29,30,&
       & 31,32,33,34,35,36,37,38,39,40,&
       & 41,42,43,44,45,46,47,&
       & 48,49,50,51,52,53,54            /)
    ELSE
      NANERADS = 27
      ALLOCATE(NANERADL(NANERADS))
      IF(LLP) WRITE(IU,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') &
                &   'NANERADL ',SIZE(NANERADL),SHAPE(NANERADL)
      NANERADL=&
       & (/  4, 5, 6, 7,11,12,14,15,&
       &    32,33,34,35,36,37,38,39,40,&
       &    45,46,47,&
       &    48,49,50,51,52,53,54 /)
    ENDIF
    NANEBR   = NFLEVG*7
    NANEBRAD = NFLEVG*8
    NANEBTCW = NFLEVG*8+NANERADS
    NANEBRH2 = NFLEVG*8+NANERADS+1
    NANEBU10 = NFLEVG*8+NANERADS+2
    NANEBV10 = NFLEVG*8+NANERADS+3
    NANEBT2  = NFLEVG*8+NANERADS+4
    NANEBSP  = NFLEVG*8+NANERADS+5
    NANEVARS = 15

    IF (LLO3) THEN
      NANEBR   = NFLEVG*7
      NANEBO3  = NFLEVG*8
      NANEBTO3 = NFLEVG*9
      NANEBRAD = NFLEVG*9+1
      NANEBTCW = NFLEVG*9+NANERADS+1
      NANEBRH2 = NFLEVG*9+NANERADS+2
      NANEBU10 = NFLEVG*9+NANERADS+3
      NANEBV10 = NFLEVG*9+NANERADS+4
      NANEBT2  = NFLEVG*9+NANERADS+5
      NANEBSP  = NFLEVG*9+NANERADS+6
      NANEVARS = 17
    ENDIF

    IF (NGHG > 0) THEN
      IANEINDEX=NANEBSP
      DO JL=1,NGHG
        IF (YGHG(JL)%LGP) THEN
          NANEBGHG(JL)  = IANEINDEX
          IANEINDEX=IANEINDEX+NFLEVG
          NANEVARS  = NANEVARS+1
        ENDIF
      ENDDO
      NANEBSP   = NANEBSP+NGHG*NFLEVG
    ENDIF

    IF (NCHEM > 0) THEN
      IANEINDEX=NANEBSP
      ICHEM=0
      DO JL=1,NCHEM
        IF (YCHEM(JL)%LGP.AND.YCHEM(JL)%LASSIM) THEN
          ICHEM=ICHEM+1
          NANEBCHEM(ICHEM)  = IANEINDEX
          IANEINDEX=IANEINDEX+NFLEVG
          NANEVARS  = NANEVARS+1
        ENDIF
      ENDDO
      IF(ICHEM /= NCHEM_ASSIM) THEN
        CALL ABOR1 ('SUANEBUF: Wrong number of CHEM fields, ICHEM/=NCHEM_ASSIM')
      ENDIF 
      NANEBSP   = NANEBSP+NCHEM_ASSIM*NFLEVG
    ENDIF

   IF(LLAERO) THEN
     IANEINDEX=NANEBSP
     DO JL=1,JB_STRUCT%JB_DATA%NAEROCV
         NANEBAERO(JL)  = IANEINDEX
         IANEINDEX=IANEINDEX+NFLEVG
         NANEVARS  = NANEVARS+1
     ENDDO
     NANEBSP   = NANEBSP+JB_STRUCT%JB_DATA%NAEROCV*NFLEVG
   ENDIF

  ENDIF

  NOANEF   = NANEBSP + 1       !  SP has to be last in list

  CALL ALLOCATE_GRIDPOINT_BUFFER ('ANEBUF',ANEBUF,NOANEF)
ELSE
  NULLIFY(ANEBUF%GPBUF)
ENDIF

!    -------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUANEBUF',1,ZHOOK_HANDLE)
END SUBROUTINE SUANEBUF

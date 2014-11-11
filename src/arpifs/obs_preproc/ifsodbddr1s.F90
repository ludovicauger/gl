SUBROUTINE IFSODBDDR1S(KCMDDR1)

!**** SUBROUTINE IFSODBDDR1S - ODB FIRST DDR CREATION (SHORT MODIFICATION)

!        D. VASILJEVIC     ECMWF    30/08/1994

!     PURPOSE
!     -------

!        MODIFIY ODB FIRST DDR (SHORT)

!**   INTERFACE
!     ---------

!        CALL IFSODBDDR1S(KCMDDR1)

!     WHERE:
!           KCMDDR1 = FIRST ODB DDR

!        IFSODBDDR1S IS CALLED BY OBADAT

!     METHOD
!     ------

!        ODB FIRST DDR IS MODIFIED

!     EXTERNALS
!     ---------

!     MODIFICATIONS
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCMA
USE YOMMKODB
USE YOMCMDDR
USE YOMCT0   , ONLY : LCANARI  ,LSCREEN
USE YOMANCS  , ONLY :      NMINPHOU ,NDAYFINH 
USE YOMLUN   , ONLY : NULOUT

!-----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(INOUT) :: KCMDDR1(NMXDCL) 

!-----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('IFSODBDDR1S',0,ZHOOK_HANDLE)
!-----------------------------------------------------------------------

IF(LSCREEN) THEN
  WRITE (NULOUT,'('' WORD 14 (LEN. OF OBS. PERIOD IN TIME UNITS) '')')
  IF(L3DVAR)    THEN 
    WRITE (NULOUT,'('' CHANGED FORM:'',I10,'' TO:'',I10)') &
     & KCMDDR1(NCD1OP ),NDAYFINH * NMINPHOU  
    KCMDDR1(NCD1OP )=  NDAYFINH * NMINPHOU
  ELSE
    WRITE (NULOUT,'('' CHANGED FORM:'',I10,'' TO:'',I10)') &
     & KCMDDR1(NCD1OP ),N4DMIN  
    KCMDDR1(NCD1OP )=  N4DMIN 
  ENDIF
  CALL FLUSH(NULOUT)
ENDIF

!*          1.16  NO. OF PERFORMED UPDATES

WRITE (NULOUT,'('' WORD 16 (NO. OF PERFORMED UPDATES) '')')
IF(.NOT.LSCREEN) THEN
  WRITE (NULOUT,'('' NOT CHANGED FORM:'',I10,'' TO:'',I10, &
   & '' FOR NON-SCREENING RUN'')') KCMDDR1(NCD1NUP),0  
ELSE
  WRITE (NULOUT,'('' NOT CHANGED FORM:'',I10,'' TO:'',I10, &
   & '' FOR     SCREENING RUN'')') KCMDDR1(NCD1NUP),-1  
ENDIF
CALL FLUSH(NULOUT)

!*          1.52  TYPE OF ANAL. (OI/VARIATIONAL/ETC.)

IF(LCANARI)     THEN
  WRITE (NULOUT,'('' WORD 52 (TYPE OF ANAL. (OI/VARIATIONAL/ETC.) '')')
  WRITE (NULOUT,'('' CHANGED FORM:'',I10,'' TO:'',I10)') &
   & KCMDDR1(NCD1TVA),1  
  KCMDDR1(NCD1TVA)=  1
ELSE
  IF(LSCREEN) THEN
    WRITE (NULOUT,'('' WORD 52 (TYPE OF ANAL. (OI/VARIATIONAL/ETC.) '')')
    IF(L3DVAR) THEN
      WRITE (NULOUT,'('' CHANGED FORM:'',I10,'' TO:'',I10)') &
       & KCMDDR1(NCD1TVA),3  
      KCMDDR1(NCD1TVA)=  3
    ELSE
      WRITE (NULOUT,'('' CHANGED FORM:'',I10,'' TO:'',I10)') &
       & KCMDDR1(NCD1TVA),4  
      KCMDDR1(NCD1TVA)=  4
    ENDIF
  ENDIF
ENDIF
CALL FLUSH(NULOUT)

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('IFSODBDDR1S',1,ZHOOK_HANDLE)
END SUBROUTINE IFSODBDDR1S

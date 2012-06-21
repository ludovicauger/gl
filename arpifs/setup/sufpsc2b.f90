SUBROUTINE SUFPSC2B(LDIO,KFIELDS,KBLIO,KIOBFR,CDIO,KIO,KSTABF,&
                    &KLENBF,KLEN,KPROMA,KPCT)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULERR
USE YOMCT0   , ONLY : NTASKS   ,LCRAYPVP ,LMLTSK   ,LMESSP
USE YOMIOS   , ONLY : JPLWFIO  ,LTRACEIO

#ifdef DOC

!**** *SUFPSC2B*  - POST-PROCESSING BUFFER/WORKFILE CONTROL

!     PURPOSE.
!     --------
!        To setup control arrays a dimensions of a buffer or workfile
!        for horizontal post-processing purpose

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPSC2B*

!        EXPLICIT ARGUMENTS
!        ------------------
!        INPUT : 
!          LDIO : .TRUE. to activate I/O scheme (workfile)
!          CDIO   : workfile name
!          KFIELDS : number of fields in buffer/workfile
!          KPROMA : horizontal segmentation
!          KPCT   : number of packets in buffer/workfile
!        OUTPUT : 
!          KBLIO  : buffer length for workfile
!          KIOBFR : number of buffers for workfile
!          KIO    : workfile number
!          KSTABF : start adresses of packets in buffer
!          KLENBF : buffer lenght for buffer
!          KLEN   : allocated length

!        IMPLICIT ARGUMENTS
!        ------------------


!     METHOD.
!     -------
!        SEE DOCUMENTATION ABOUT FULL-POS.

!     EXTERNALS.
!     ----------
!        NONE.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        Original 98-10-08 from SUFPSC2/SUFPIOS
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


CHARACTER, INTENT(IN) :: CDIO*(*)
INTEGER_M,   INTENT(IN) :: KFIELDS, KPROMA, KPCT

LOGICAL,   INTENT(INOUT) :: LDIO

INTEGER_M, INTENT(OUT) :: KSTABF(KPCT), KLENBF, KLEN
INTEGER_M, INTENT(OUT) :: KBLIO, KIOBFR, KIO

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEN, IUSERS, JPCT


!     ------------------------------------------------------------------


!*       1. CONTROL AVAILABILITY OF I/O SCHEME
!           ----------------------------------

IF (LDIO) THEN
  IF (KFIELDS == 0) THEN
    LDIO=.FALSE.
  ELSEIF (LMESSP.OR..NOT.LCRAYPVP) THEN
    WRITE(NULERR,*) ' SUFPSC2B : I/O SCHEME SWITCHED OFF'
    LDIO=.FALSE.
  ENDIF
ENDIF


!*       2. BUFFER LENGTH & I/O PARAMETRES
!           ------------------------------


ILEN=KPROMA*KFIELDS
IF (LDIO) THEN
  KLENBF=0
  KLEN=ILEN
ELSE
  KLENBF=ILEN*KPCT
  KLEN=ILEN*KPCT
ENDIF
KBLIO=((ILEN-1)/JPLWFIO+1)*JPLWFIO
KIOBFR=NTASKS


!       3.    OPEN FILE
!             ---------

IF (LDIO) THEN
  IF(LMLTSK) THEN
    IUSERS=NTASKS+1
  ELSE
    IUSERS=1
  ENDIF
  CALL MIOOPEN(CDIO,KIO,'RAW',KPCT,IUSERS,LTRACEIO,.TRUE.)
ENDIF

!*       4. COMPUTE START ADRESS OF EACH PACKET IN BUFFER
!           ---------------------------------------------

IF (LDIO) THEN
!       Useless for I/O actually
  KSTABF(:)=0
ELSE
  DO JPCT=1,KPCT
    KSTABF(JPCT)=ILEN*(JPCT-1)
  ENDDO
ENDIF

RETURN
END SUBROUTINE SUFPSC2B

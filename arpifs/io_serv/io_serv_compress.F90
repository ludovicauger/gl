SUBROUTINE IO_SERV_COMPRESS (YDIOS, YDFL, YDH1, KFLDDOM, KFLDOFF, YDFLDSC, PFLBUFR, YDCPDSC)

!**** *IO_SERV_COMPRESS*  - Compress field data

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-09-2012 : Cleaning
!      P.Marguinaud : 10-10-2013 : Wre-write without fifo stuff


USE PARKIND1,   ONLY : JPRB, JPIM
USE YOMHOOK,    ONLY : LHOOK, DR_HOOK
USE YOMIO_SERV, ONLY : IO_SERV
USE IOFLDDESC_MOD,    ONLY : IOFLDDESC
USE IOCPTDESC_MOD,    ONLY : IOCPTDESC
USE YOMIO_SERV_HDR,   ONLY : IO_SERV_HDR1
USE YOMIO_SERV_FALFI, ONLY : IO_SERV_FALFI

IMPLICIT NONE

TYPE (IO_SERV),                          INTENT (INOUT) :: YDIOS
TYPE (IO_SERV_FALFI),                    INTENT (INOUT) :: YDFL
TYPE (IO_SERV_HDR1),                     INTENT (IN)    :: YDH1
INTEGER (KIND=JPIM),                     INTENT (IN)    :: KFLDDOM 
INTEGER (KIND=JPIM),                     INTENT (IN)    :: KFLDOFF 
TYPE (IOFLDDESC),                        INTENT (IN)    :: YDFLDSC 
REAL (KIND=JPRB),               TARGET,  INTENT (INOUT) :: PFLBUFR (:)
TYPE (IOCPTDESC),                        INTENT (INOUT) :: YDCPDSC 

#include "io_serv_wrspeca_compress.intfb.h"
#include "io_serv_wrgp2fa_compress.intfb.h"
#include "io_serv_prepacka1_compress.intfb.h"

REAL (KIND=JPRB), POINTER :: ZBUFFLD (:), ZBUFCPT (:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_COMPRESS',0,ZHOOK_HANDLE)

ZBUFFLD => PFLBUFR (KFLDOFF+1:KFLDOFF+YDFLDSC%NFLSZ)
ZBUFCPT => PFLBUFR (KFLDOFF+1:KFLDOFF+YDFLDSC%NSIZPK)

IF (KFLDDOM == 0) THEN
  IF (YDFLDSC%LSPEC) THEN
    CALL IO_SERV_WRSPECA_COMPRESS (YDIOS, YDH1, YDFL%YFA, YDFLDSC, ZBUFFLD, YDCPDSC, ZBUFCPT)
  ELSE                                                                
    CALL IO_SERV_WRGP2FA_COMPRESS (YDIOS, YDH1, YDFL%YFA, YDFLDSC, ZBUFFLD, YDCPDSC, ZBUFCPT)
  ENDIF                                                               
ELSE                                                                  
  CALL IO_SERV_PREPACKA1_COMPRESS (YDIOS, YDH1, YDFL%YFA, YDFLDSC, ZBUFFLD, YDCPDSC, ZBUFCPT, KDOM=KFLDDOM)
ENDIF

IF (LHOOK) CALL DR_HOOK ('IO_SERV_COMPRESS',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_COMPRESS

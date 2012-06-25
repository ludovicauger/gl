SUBROUTINE EWRIMOVA(KVERS, CD_CLMOD, KUSED,KINDAT,KSSSSS,KSTTYP,KSMAX,KFLEVG,&
 & KDEB,KFIN,LD_LLMAP,PERPK,PELON0,PELAT0,PELONC,PELATC,LD_LMRT,PEDELX,PEDELY,&
 & PELON1,PELAT1,PELON2,PELAT2,PRA,KPPPSH)

!**** *EWRIMOVA* -

!     Purpose.
!     --------
!        Write Header of movies file in 32 bits for aladin

!**   Interface.
!     ----------
!        *CALL* *EWRIMOVA

!     Method.
!     -------

!     Author.
!     -------

!     Modifications.
!     --------------
!        Original : 98-03-13
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib 05-03-10 : no more compiler directive needed
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
USE YOMOP , ONLY : NCADFORM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KVERS 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CD_CLMOD
INTEGER(KIND=JPIM),INTENT(IN)    :: KUSED 
INTEGER(KIND=JPIM),INTENT(IN)    :: KINDAT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSSSSS 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTTYP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEVG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDEB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIN 
LOGICAL           ,INTENT(IN)    :: LD_LLMAP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PERPK 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PELON0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PELAT0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PELONC 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PELATC 
LOGICAL           ,INTENT(IN)    :: LD_LMRT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEDELX 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEDELY 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PELON1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PELAT1 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PELON2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PELAT2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPPPSH 

!     ------------------------------------------------------------------

! The next two declarations in simple precision is justified 
! to write out the file in simple precision
REAL(KIND=JPRM) :: ZRPK,ZLONC,ZLATC,ZLON0,ZLAT0,ZDELX,ZDELY,ZLON1
REAL(KIND=JPRM) :: ZLAT1,ZLON2,ZLAT2,ZRA,ZERO

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWRIMOVA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

! Convert to simple precision
ZRPK=PERPK
ZLONC=PELONC
ZLATC=PELATC
ZLON0=PELON0
ZLAT0=PELAT0
ZDELX=PEDELX
ZDELY=PEDELY
ZLON1=PELON1
ZLAT1=PELAT1
ZLON2=PELON2
ZLAT2=PELAT2
ZRA=PRA

! Write out
WRITE (KPPPSH) KVERS, CD_CLMOD, KUSED
IF (NCADFORM == 0) THEN
  ZERO=0._JPRM
  WRITE (KPPPSH) KINDAT,KSSSSS,KSTTYP,KSMAX,KFLEVG,KDEB,KFIN,LD_LLMAP,0,0,0,&
   & ZRPK,ZERO,ZERO,ZERO,ZLON0,ZLAT0,ZLON1,ZLAT1,ZLON2,ZLAT2,ZRA  
ELSE
  WRITE (KPPPSH) KINDAT,KSSSSS,KSTTYP,KSMAX,KFLEVG,KDEB,KFIN,LD_LLMAP,ZRPK,&
   & ZLON0,ZLAT0,ZLONC,ZLATC,LD_LMRT,ZDELX,ZDELY,ZLON1,ZLAT1,ZLON2,ZLAT2,ZRA
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWRIMOVA',1,ZHOOK_HANDLE)
END SUBROUTINE EWRIMOVA

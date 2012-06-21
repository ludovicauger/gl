SUBROUTINE CARCFO
!-----------------------------------------------------------------------
!   CARCFO : Recopie du fichier d'observations a l'issue de CANARI
!   ------
!  auteur        : Ph.Caille  01/92 
!  modifications : Ph.Caille  08/96  passage du cmafoc au cmafoc
!                  D. Paradis 11/97  retrait du halo si LMESSP=T
!-----------------------------------------------------------------------
!  Sequence d'appel     : CALL CARCFO
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOT
USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MOBDD1   ,MOBDD2
USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,&
            &NCMOTP   ,NCMNLV   ,NCMONM   ,NCMRLN
USE YOMCMBDY , ONLY : NCMVNM   ,NCMPRL   ,NCMRBPIO
USE YOMVNMB  , ONLY : NVNUMB
USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
USE YOMANCS  , ONLY : RMDI
USE YOMCMDDR , ONLY : NCD1AL   ,NCD1DR   ,NCD1TO   ,&
            &NCD1RM   ,NCD1NSY  ,NCD1NAI  ,NCD1NSA  ,NCD1NDB  ,&
            &NCD1NTE  ,NCD1NPI  ,NCD1NSM  ,NCD1NT   ,NCD1NPA  ,&
            &NCD1SC   ,NCD1NRR  ,NCD2SAI1 ,NCD2SAT1
USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,&
            &NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,&
            &NRARAD
USE YOMCT0   , ONLY : NPROC    ,LMESSP
USE YOMMP    , ONLY : MYPROC
USE YOMDIMHA , ONLY : NOBSTOTHA,NOBSLENHA,NOBSMXLHA,NOBSHADDR1,NOBSHADDR2
USE YOMGLOBS , ONLY : NOBTOTP
USE YOMCUN   , ONLY : CMAFILES


IMPLICIT NONE


#include "fcobs.h"

REAL_B    , DIMENSION(:),   ALLOCATABLE :: ZROBSAR

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADO, IADW, ICMBLN, ICMHLN, IFIN, ILENROBINIT,&
             &ILFW, ILNTOT, ILRIW, INBO, INLV, IOTP, IVNM, &
             &J, JO, JROC, JW

!-----------------------------------------------------------------------

WRITE (NULOUT,101)

101 FORMAT(//,6X,23('*'),/,6X,'*   Debut de CARCFO   *',/,6X,23('*'))

!-----------------------------------------------------------------------
!  - 1 -  Conversion des pressions ( Log P en P ).
!         ------------------------

DO JO = 1 , NOBTOT
  IADO   = MOBPNT(JO)
  ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
  ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
  ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
  ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
  IOTP   = INTREA(ROBSAR(IADO+NCMOTP))
  INLV   = INTREA(ROBSAR(IADO+NCMNLV))
  DO JW = 1 , INLV
    IADW = IADO + ICMHLN + (JW-1)*ICMBLN
    IVNM = INTREA(ROBSAR(IADW+NCMVNM))
    IF ( ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO) /= RMDI )&
     &ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO) =&
     &EXP( ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO) )
    IF ( IVNM == NVNUMB(4) .AND. ROBSAR(IADW+NCMPRL) /= RMDI )&
     &ROBSAR(IADW+NCMPRL) = NINT ( EXP(ROBSAR(IADW+NCMPRL)) )
  ENDDO
ENDDO

!-----------------------------------------------------------------------
!  - 2 -  Retrait du halo si LMESSP = .T.
!         -------------------------------

IF (LMESSP.AND.NPROC > 1) THEN

! Si halo vide, pas de boulot...
  IF (NOBSLENHA == 0) GOTO 200

  ILENROBINIT = MOBDD1(NCD1AL) - NOBSLENHA
  ALLOCATE (ZROBSAR(ILENROBINIT))
  ZROBSAR = ROBSAR(1:ILENROBINIT)
  DEALLOCATE (ROBSAR)
  ALLOCATE (ROBSAR(ILENROBINIT))
  ROBSAR = ZROBSAR
  DEALLOCATE (ZROBSAR)

! mise a jour des MOBDD1 et MOBDD2
  MOBDD1(NCD1RM)  = NOBSMXLHA
  MOBDD1(NCD1DR) = MOBDD1(NCD1DR) - NOBSTOTHA(MYPROC)
  MOBDD1(NCD1TO) = MOBDD1(NCD1TO) - NOBSTOTHA(MYPROC)
  MOBDD1(NCD1AL) = MOBDD1(NCD1AL) - NOBSLENHA
  MOBDD1(NCD1NSY) = MOBDD1(NCD1NSY) - NOBSHADDR1(NSYNOP)
  MOBDD1(NCD1NAI) = MOBDD1(NCD1NAI) - NOBSHADDR1(NAIREP)
  MOBDD1(NCD1NSA) = MOBDD1(NCD1NSA) - NOBSHADDR1(NSATOB)
  MOBDD1(NCD1NDB) = MOBDD1(NCD1NDB) - NOBSHADDR1(NDRIBU)
  MOBDD1(NCD1NTE) = MOBDD1(NCD1NTE) - NOBSHADDR1(NTEMP)
  MOBDD1(NCD1NPI) = MOBDD1(NCD1NPI) - NOBSHADDR1(NPILOT)
  MOBDD1(NCD1NSM) = MOBDD1(NCD1NSM) - NOBSHADDR1(NSATEM)
  MOBDD1(NCD1NPA) = MOBDD1(NCD1NPA) - NOBSHADDR1(NPAOB)
  MOBDD1(NCD1SC ) = MOBDD1(NCD1SC ) - NOBSHADDR1(NSCATT)
  MOBDD1(NCD1NRR) = MOBDD1(NCD1NRR) - NOBSHADDR1(NRARAD)
  MOBDD1(NCD1NT)  = MOBDD1(NCD1NT)  - NOBSHADDR1(11)
  DO J = 1 , 6
    IF (NOBSHADDR2(J+6) == 0) CYCLE
    MOBDD2(NCD2SAT1+(J-1)*2) = MOBDD2(NCD2SAT1+(J-1)*2) -NOBSHADDR2(J+6)
    IF (MOBDD2(NCD2SAT1+(J-1)*2) == 0) THEN
      MOBDD2(NCD2SAI1+(J-1)*2) = 0
    ENDIF
  ENDDO
  200 CONTINUE
ENDIF

!-----------------------------------------------------------------------
!  - 3 -  Nouvelle initialisation de NCMONM
!         ---------------------------------

ILNTOT = MOBDD1(NCD1AL)
IFIN = 0
INBO = 0
! Dans le cas distribue avec NPROC>1, la numerotation des obs est globale,
! par # de proc croissant.
IF (LMESSP.AND.MYPROC > 1) THEN
  DO JROC = 2,MYPROC
    INBO = INBO + NOBTOTP(JROC-1) - NOBSTOTHA(JROC-1)
  ENDDO
ENDIF

301 IF ( IFIN < MOBDD1(NCD1AL) ) THEN
  INBO = INBO + 1
  ROBSAR(IFIN+NCMONM) = REAL(INBO,KIND(ROBSAR))
  IFIN = IFIN + INT(ROBSAR(IFIN+NCMRLN))
  GOTO 301
ENDIF

!-----------------------------------------------------------------------
!  - 4 -  Recopie du fichier d'observations.
!         ---------------------------------

IF (.NOT.LMESSP) THEN
  WRITE (NULOUT,401)
  CALL WRITEOBA(20,'CMAFOCF',1)
ELSE
  WRITE (NULOUT,402) CMAFILES(1)
  CALL WRITEOBA(NCMAFL(1),CMAFILES(1),1)
ENDIF

WRITE (NULOUT,403)

401 FORMAT(/,' Creation du fichier CMAFOCF ')
402 FORMAT(/,' Creation du fichier ',A12)
403 FORMAT(/,6X,21('*'),/,6X,'*   Fin de CARCFO   *',/,6X,21('*'),//)

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE CARCFO

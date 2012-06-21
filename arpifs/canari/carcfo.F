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

      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MOBDD1   ,MOBDD2
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,
     &            NCMOTP   ,NCMNLV   ,NCMONM   ,NCMRLN
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPRL   ,NCMRBPIO
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
      USE YOMANCS  , ONLY : RMDI
      USE YOMCMDDR , ONLY : NCD1AL   ,NCD1DR   ,NCD1TO   ,
     &            NCD1RM   ,NCD1NSY  ,NCD1NAI  ,NCD1NSA  ,NCD1NDB  ,
     &            NCD1NTE  ,NCD1NPI  ,NCD1NSM  ,NCD1NT   ,NCD1NPA  ,
     &            NCD1SC   ,NCD1NRR  ,NCD2SAI1 ,NCD2SAT1
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,
     &            NRARAD
      USE YOMCT0   , ONLY : NPROC    ,LMESSP
      USE YOMMP    , ONLY : MYPROC
      USE YOMDIMHA , ONLY : NOBSTOTHA,NOBSLENHA,NOBSMXLHA,
     &          NOBSHADDR1,NOBSHADDR2
      USE YOMGLOBS , ONLY : NOBTOTP
      USE YOMCUN   , ONLY : CMAFILES

      IMPLICIT   LOGICAL(L)

#include "fcobs.h"

      REAL    , DIMENSION(:),   ALLOCATABLE :: ZROBSAR
!-----------------------------------------------------------------------

      WRITE (NULOUT,101)

 101  FORMAT(//,6X,23('*'),/,6X,'*   Debut de CARCFO   *',/,6X,23('*'))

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
          IF ( ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO).NE.RMDI )
     &      ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO) =
     &         EXP( ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO) )
          IF ( IVNM.EQ.NVNUMB(4) .AND. ROBSAR(IADW+NCMPRL).NE.RMDI ) 
     &      ROBSAR(IADW+NCMPRL) = NINT ( EXP(ROBSAR(IADW+NCMPRL)) )
        ENDDO
      ENDDO

!-----------------------------------------------------------------------
!  - 2 -  Retrait du halo si LMESSP = .T.
!         -------------------------------

      IF (LMESSP.AND.NPROC.GT.1) THEN

! Si halo vide, pas de boulot...
        IF (NOBSLENHA.EQ.0) GOTO 200

        ILENROBINIT = MOBDD1(NCD1AL,1) - NOBSLENHA
        ALLOCATE (ZROBSAR(ILENROBINIT))
        ZROBSAR = ROBSAR(1:ILENROBINIT)
        DEALLOCATE (ROBSAR)
        ALLOCATE (ROBSAR(ILENROBINIT))
        ROBSAR = ZROBSAR
        DEALLOCATE (ZROBSAR)

! mise a jour des MOBDD1 et MOBDD2
        MOBDD1(NCD1RM,1)  = NOBSMXLHA
        MOBDD1(NCD1DR,1) = MOBDD1(NCD1DR,1) - NOBSTOTHA(MYPROC)
        MOBDD1(NCD1TO,1) = MOBDD1(NCD1TO,1) - NOBSTOTHA(MYPROC)
        MOBDD1(NCD1AL,1) = MOBDD1(NCD1AL,1) - NOBSLENHA
        MOBDD1(NCD1NSY,1) = MOBDD1(NCD1NSY,1) - NOBSHADDR1(NSYNOP)
        MOBDD1(NCD1NAI,1) = MOBDD1(NCD1NAI,1) - NOBSHADDR1(NAIREP)
        MOBDD1(NCD1NSA,1) = MOBDD1(NCD1NSA,1) - NOBSHADDR1(NSATOB)
        MOBDD1(NCD1NDB,1) = MOBDD1(NCD1NDB,1) - NOBSHADDR1(NDRIBU)
        MOBDD1(NCD1NTE,1) = MOBDD1(NCD1NTE,1) - NOBSHADDR1(NTEMP)
        MOBDD1(NCD1NPI,1) = MOBDD1(NCD1NPI,1) - NOBSHADDR1(NPILOT)
        MOBDD1(NCD1NSM,1) = MOBDD1(NCD1NSM,1) - NOBSHADDR1(NSATEM)
        MOBDD1(NCD1NPA,1) = MOBDD1(NCD1NPA,1) - NOBSHADDR1(NPAOB)
        MOBDD1(NCD1SC ,1) = MOBDD1(NCD1SC ,1) - NOBSHADDR1(NSCATT)
        MOBDD1(NCD1NRR,1) = MOBDD1(NCD1NRR,1) - NOBSHADDR1(NRARAD)
        MOBDD1(NCD1NT,1)  = MOBDD1(NCD1NT,1)  - NOBSHADDR1(11)
        DO J = 1 , 6
          IF (NOBSHADDR2(J+6).EQ.0) CYCLE
          MOBDD2(NCD2SAT1+(J-1)*2,1) = MOBDD2(NCD2SAT1+(J-1)*2,1) -
     &                                 NOBSHADDR2(J+6)
          IF (MOBDD2(NCD2SAT1+(J-1)*2,1).EQ.0) THEN
            MOBDD2(NCD2SAI1+(J-1)*2,1) = 0
          ENDIF
        ENDDO
 200    CONTINUE
      ENDIF

!-----------------------------------------------------------------------
!  - 3 -  Nouvelle initialisation de NCMONM
!         ---------------------------------

      ILNTOT = MOBDD1(NCD1AL,1)
      IFIN = 0
      INBO = 0
! Dans le cas distribue avec NPROC>1, la numerotation des obs est globale,
! par # de proc croissant.
      IF (LMESSP.AND.MYPROC.GT.1) THEN
        DO JROC = 2,MYPROC
          INBO = INBO + NOBTOTP(JROC-1) - NOBSTOTHA(JROC-1)
        ENDDO
      ENDIF

 301  IF ( IFIN.LT.MOBDD1(NCD1AL,1) ) THEN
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
        CALL WRITEOBA(20,'CMAFOCF',1,1)
      ELSE
        WRITE (NULOUT,402) CMAFILES(1)
        CALL WRITEOBA(NCMAFL(1),CMAFILES(1),1,1)
      ENDIF

      WRITE (NULOUT,403)

 401  FORMAT(/,' Creation du fichier CMAFOCF ')
 402  FORMAT(/,' Creation du fichier ',A12)
 403  FORMAT(/,6X,21('*'),/,6X,'*   Fin de CARCFO   *',/,6X,21('*'),//)

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CARCFO

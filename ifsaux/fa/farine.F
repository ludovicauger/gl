      SUBROUTINE FARINE ( KOPTIO )
CBIB * copy  FACOM0
#include "facom0.h"
C****
C        Ce sous-programme est charge des INITIALISATIONS du logiciel
C     de Fichiers ARPEGE FA ( Routine d'INitialisation )
C**
C        Argument : KOPTIO  ==> OPTION concernant le mode d'utilisation.
C                  (Entree)     (MULTI-TACHE ou NON)
C     VALEURS POSSIBLES : 0 ==> Mode MONO-Tache prescrit;
C                         1 ==> Mode MULTI-Taches prescrit;
C                         2 ==> Utilisation du mode par defaut si c'est
C                               le premier appel; sinon on garde le mode
C                               prescrit anterieurement .
C
CBIB * copy  FACOM1
#include "facomp.h"
#include "facom1.h"
C
      INTEGER KOPTIO
C
      INTEGER IREP, J, JN, IDEBUT, IFIN, INDM, INDN, INIMES, INUMER
      INTEGER JJPUIS
C
      LOGICAL LLPREA, LLDEFM, LLNMUL, LLASGN, LLREL
      SAVE LLPREA, LLDEFM
C
      DATA LLPREA /.TRUE./, LLDEFM /.FALSE./
C
CBIB * copy  FACOM2
#include "facom2.h"
C
      IF (KOPTIO.LT.0.OR.KOPTIO.GT.2) THEN
        IREP=-52
        GOTO 1001
      ENDIF
C
      IF (LLPREA) THEN
C
C         C'EST LE PREMIER APPEL AU sous-programme - INITIALISATIONS .
C
        NFIOUV=0
        NCADEF=0
        NRFAGA=1
        NIMSGA=1
        NBIPDG=24
        NBICSP=24
        NPUILA=1
        NSTROI=10
        NMIDPL=5
        NIGRIB=2
        LFAMOP=.FALSE.
        LERRFA(0)=.TRUE.
        NIVOMS(0)=0
        NCPCAD=LEN (CNOMCA(1))
        SPSMIN=45000.
        SPSMAX=110000.
        MPRESX=100000
	MALTIX=100000
	MPOTVX=1000
	MTETAX=1000
        NBIMAC=64
        NBIMAX=31
        LIGARD=.FALSE.
        NTYPTX=2
        NXNIVV=JPXNIV
        NXTRON=JPXTRO
        NXLATI=JPXLAT
        NXLONG=JPXLON
C
        DO 101 J=1,JPNXFA
        NULOGI(J)=JPNIIL
  101   CONTINUE
C
        DO 102 J=1,JPNXCA
        CNOMCA(J)=' '
  102   CONTINUE
C
        DO 1020 J=1,JPXNOM
        CHAINC(J:J)='?'
 1020   CONTINUE
C
        DO 103 JN=1,JPXTRO
        XLAP1D(JN,0)=REAL (JN*(JN+1))
        XLAP1D(JN,1)=1./XLAP1D(JN,0)
  103   CONTINUE
	DO 1030 JN=1,JPXTRO*JPXTRO
	INDN=1+(JN-1)/JPXTRO
	INDM=JN-(INDN-1)*JPXTRO
	XLAP1DA(JN,0)=REAL (INDN**2+INDM**2)
        XLAP1DA(JN,1)=1./XLAP1DA(JN,0)
 1030   CONTINUE
C
        DO 106 JN=1,JPXTRO
        IDEBUT=JN**2+1
        IFIN=(1+JN)**2
C
        DO 105 JJPUIS=1,JPUILA
C
        DO 104 J=IDEBUT,IFIN
        XLAP2D(J,JJPUIS,0)=XLAP1D(JN,0)**JJPUIS
        XLAP2D(J,JJPUIS,1)=1./XLAP2D(J,JJPUIS,0)
  104   CONTINUE
C        
  105   CONTINUE
C
  106   CONTINUE
        DO 1040 JN=1,JPXTRO*JPXTRO 
        DO 1040 JJPUIS=1,JPUILA
	XLAP2DA(JN,JJPUIS,0)=XLAP1DA(JN,0)**JJPUIS
	XLAP2DA(JN,JJPUIS,1)=1./XLAP2DA(JN,JJPUIS,0)
 1040   CONTINUE
C
        LLPREA=.FALSE.
        LLNMUL=(KOPTIO.EQ.1).OR.(KOPTIO.EQ.2.AND.LLDEFM)
        LLASGN=LLNMUL
        LLREL=.FALSE.
        CALL LFIINI(KOPTIO)
C
      ELSEIF (KOPTIO.EQ.2) THEN
C
C         CE N'EST PAS LE PREMIER APPEL, MAIS COMME L'ARGUMENT VAUT 2,
C         ON LAISSE LES CHOSES EN PLACE .
C
        LLNMUL=LFAMUL
        LLASGN=.FALSE.
        LLREL =.FALSE.
C
      ELSE
        LLNMUL=KOPTIO.EQ.1
        LLASGN=LLNMUL.AND.(.NOT.LFAMUL)
        LLREL =(.NOT.LLNMUL).AND.LFAMUL
C
C     CE N'EST PAS LE PREMIER APPEL ET LE MODE EST PASSE 'EXPLICITEMENT'
C
        IF ((LLASGN.OR.LLREL).AND.NFIOUV.NE.0) THEN
          IREP=-54
          GOTO 1001
        ENDIF
C
        CALL LFIINI(KOPTIO)
C
      ENDIF
C
      LFAMUL=LLNMUL
      IREP=0
C
      IF (LLASGN) THEN
        CALL LFIVER (VRGLAS,'ASGN')
      ELSEIF (LLREL) THEN
        CALL LFIVER (VRGLAS,'REL')
      ENDIF
C
 1001 CONTINUE
C
C        MESSAGERIE EVENTUELLE, AVEC ABORT SI NECESSAIRE .
C
      LLFATA=IREP.NE.0.AND.NRFAGA.NE.2
C
      IF (LLFATA.OR.LFAMOP) THEN
        INIMES=2
      ELSEIF (IREP.NE.0) THEN
        INIMES=0
      ELSEIF (NIMSGA.EQ.2) THEN
        INIMES=2
      ELSE
        RETURN
      ENDIF
C
      CLNSPR='FARINE'
      INUMER=JPNIIL
C
      IF (MAX0 (INIMES,NIMSGA).EQ.2) THEN
        WRITE (UNIT=CLMESS,FMT='(''KOPTIO='',I5,'', CODE INTERNE='',I4)'
     S         ) KOPTIO,IREP
        IF (INIMES.NE.2) CALL FAIPAR (INUMER,NIMSGA,IREP,.FALSE.,CLMESS,
     S                                CLNSPR,CLACTI,.FALSE.)
      ENDIF
C
      CALL FAIPAR (INUMER,INIMES,IREP,LLFATA,CLMESS,CLNSPR,CLACTI,
     S             .FALSE.)
C
      RETURN
      END

      SUBROUTINE FAGOTE ( KREP, KNUMER, KNGRIB, KNBPDG, KNBCSP, KSTRON,
     S                    KPUILA, KDMOPL )
#include "facom0.h"
C****
C        Ce sous-programme permet d'ajuster, pour un fichier ARPEGE
C     ouvert, les options liees au codage GRIB des champs.
C     CES OPTIONS NE SONT UTILISEES QUE POUR (RE)ECRIRE DES CHAMPS
C     codes en GRIB.
C       ( Grib, Options Techniques Effectives )
C**
C     Arguments : KREP   (Sortie) ==> Code-reponse du sous-programme;
C                 KNUMER (Entree) ==> Numero d'Unite Logique concernee;
C                 KNGRIB (Entree) ==> Niveau de codage GRIB (0,1,2);
C                 KNBPDG (Entree) ==> Nombre de bits par valeur point-
C                                     de-grille;
C                 KNBCSP (Entree) ==> Nombre de bits par partie reelle/
C                                     imaginaire de coeff. spectral;
C                 KSTRON (Entree) ==> Sous-troncature non compactee;
C                 KPUILA (Entree) ==> Puissance de laplacien;
C                 KDMOPL (Entree) ==> Degre de modulation de KPUILA.
C
C     Remarque:  KSTRON egal a -1 est accepte; dans ce cas on indexera
C                (pour chaque champ spectral ecrit) la sous-troncature
C                effective sur la troncature et sur le nombre de bits
C                par valeur compactee.
C                 
C
#include "precision.h"
C
#include "facomp.h"
#include "facom1.h"
C
      INTEGER KREP, KNUMER, KNGRIB, KNBPDG, KNBCSP, KSTRON, KPUILA
      INTEGER KDMOPL
C
      INTEGER IMINIM, IREP, IRANGC, ITRONC, J, INIMES, IRANG, ITYPTR
      INTEGER IPUILA
C
      LOGICAL LLVERF
C
#include "facom2.h"
C**
C     1.  -  CONTROLES ET INITIALISATIONS.
C-----------------------------------------------------------------------
C
      LLVERF=.FALSE.
      IMINIM=MIN (1+KNGRIB,2+KNBPDG,2+KNBCSP,2+KSTRON,1+KDMOPL)
      CALL FANUMU (KNUMER,IRANG)
C
      IF (IRANG.EQ.0) THEN
        IREP=-51
        GOTO 1001
      ELSEIF (IMINIM.LE.0) THEN
        IREP=-64
        GOTO 1001
      ELSEIF (KNBPDG*KNBCSP.EQ.0 .AND. KNGRIB.GT.0) THEN
        IREP=-64
        GOTO 1001
      ELSEIF (KNGRIB.GT.2) THEN
        IREP=-96
        GOTO 1001
      ELSEIF (MAX (KNBPDG,KNBCSP).GT.NBIMAX) THEN
        IREP=-97
        GOTO 1001
      ELSEIF (IABS (KPUILA).GT.2**15-1) THEN
        IREP=-98
        GOTO 1001
      ENDIF
C
C         Verrouillage eventuel du fichier.
C
      IF (LFAMUL) CALL LFIVER (VRFICH(IRANG),'ON')
      LLVERF=LFAMUL
C
      IRANGC=NUCADR(IRANG)
      ITRONC=MTRONC(IRANGC)
      ITYPTR=NTYPTR(IRANGC)
C
      IF (KSTRON.GE.ITRONC) THEN
        IREP=-99
        GOTO 1001
      ELSEIF (ITYPTR.LT.0.AND.KSTRON.GE.(-ITYPTR)) THEN
        IREP=-99
        GOTO 1001
      ENDIF
C**
C     2.  -  STOCKAGE DES NOUVEAUX PARAMETRES.
C-----------------------------------------------------------------------
C
      IPUILA=NPUFLA(IRANG)
C
      NFGRIB(IRANG)=KNGRIB
      NBFPDG(IRANG)=KNBPDG
      NBFCSP(IRANG)=KNBCSP
      NSTROF(IRANG)=KSTRON
      NPUFLA(IRANG)=KPUILA
      NMFDPL(IRANG)=KDMOPL
      IREP=0
C
C Appel a FAINOC pour interpreter les eventuels defauts
C de -1 pris par NBFPDG, NBFCSP, NSTROF et NPUFLA en
C IRANG-ieme position.
C
      CALL FAINOC ( IRANG )
C
      IF (KPUILA.NE.IPUILA) THEN
        IPUILA=NPUFLA(IRANG)
C
        IF (IPUILA.GT.0) THEN
C
          DO 201 J=1,ITRONC
          FLAP1D(J,IRANG)=XLAP1D(J,0)**IPUILA
  201     CONTINUE
C
        ELSEIF (IPUILA.LT.0) THEN
C
          DO 202 J=1,ITRONC
          FLAP1D(J,IRANG)=XLAP1D(J,1)**(-IPUILA)
  202     CONTINUE
C
        ENDIF
C
      ENDIF
C
C**
C    10.  -  PHASE TERMINALE : MESSAGERIE, AVEC "ABORT" EVENTUEL,
C            VIA LE SOUS-PROGRAMME "FAIPAR" .
C-----------------------------------------------------------------------
C
 1001 CONTINUE
      KREP=IREP
      LLFATA=LLMOER (IREP,IRANG)
C
C        Deverrouillage eventuel du fichier.
C
      IF (LLVERF) CALL LFIVER (VRFICH(IRANG),'OFF')
C
      IF (LLFATA) THEN
        INIMES=2
      ELSE
        INIMES=IXNVMS(IRANG)
      ENDIF
C
      IF (.NOT.LLFATA.AND.INIMES.NE.2) RETURN
C
      CLNSPR='FAGOTE'
C
C***** FAZZZZ - KREP=iiii, KNUMER=iii, KNGRIB=ii, KNBPDG=iii,   *****
C*****          KNBCSP=iii, KSTRON=ii, KPUILA=iii, KDMOPL=iii  *****
      WRITE (UNIT=CLMESS,FMT='(''KREP='',I4,'', KNUMER='',I3,
     S       '', KNGRIB='',I2,'', KNBPDG='',I3,'', KNBCSP='',I3,
     S       '', KSTRON='',I2,'', KPUILA='',I3,'', KDMOPL='',I3)')
     S   KREP,KNUMER,KNGRIB,KNBPDG,KNBCSP,KSTRON,KPUILA,KDMOPL
      CALL FAIPAR (KNUMER,INIMES,IREP,LLFATA,CLMESS,CLNSPR,
     S             CLACTI,.FALSE.)
C
      RETURN
      END

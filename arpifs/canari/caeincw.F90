SUBROUTINE CAEINCW(YDGEOMETRY,YDSURF)
!****--------------------------------------------------------------------------
!****  CAEINCW : ECRITURE DES INCREMENTS DE CONTENU EN EAU DU SOL
!****  --------- 
!****   Auteur :      D. GIARD    09/96
!****      Mod :      E. BAZILE   01/97 Ecriture du biais moyen de temperature
!****                                    et d'humidite
!****                 F.Taillefer 02/98 Utilisation GPPBUF
!****                 F.Taillefer 02/98 Codage cas LMESSP=.T.
!    R. El Khatib : 99-12-28 remove poles rows
!****--------------------------------------------------------------------------
!  BUT : ECRITURE DES INCREMENTS PRECEDENTS DE CONTENU EN EAU DU SOL
!  ---   

!  ROUTINE APPELANTE :    *CANARI*
!  -----------------

!  SOUS-PROGRAMME APPELE : routines d'utilisation des fichiers LFI
!  ---------------------   SC2RDG  DIWRGRID

!  ARGUMENT D'ENTREE :
!  -----------------
!  ARGUMENT DE SORTIE :
!  ------------------

!  MODIFICATIONS :
!  -------------
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!   M.Hamrud      01-Jul-2006 Revised surface fields
!   R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!   K. Yessad (July 2014): Move some variables.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!--------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : MYPROC
USE YOMRIP0  , ONLY : NINDAT, NSSSSS
USE YOMCT0   , ONLY : CNMEXP
USE YOMOPH0  , ONLY : CNMCA
USE QACVEG   , ONLY : NLISSEW
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV

!--------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TSURF), INTENT(INOUT) :: YDSURF
INTEGER(KIND=JPIM) :: IDATEF(11)
CHARACTER :: CLNOMF*16,CLMESS(3)*40
REAL(KIND=JPRB) :: ZREAL(YDGEOMETRY%YRGEM%NGPTOTG,5),ZFIELD(YDGEOMETRY%YRGEM%NGPTOT,5)

INTEGER(KIND=JPIM) :: IARI, IARP, IEND, IFLD, ILEC,&
 & IND, IBLK, IPROLEC, IREP, ISBA, IST, IUNIT,&
 & J, JD, JFLD, JL, JSTGLO  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--------------------------------------------------------------------------

#include "fcttim.func.h"

#include "abor1.intfb.h"

!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAEINCW',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, NGPTOTG=>YDGEM%NGPTOTG, &
 & SP_CI=>YDSURF%SP_CI, YSP_CI=>YDSURF%YSP_CI, YSP_CID=>YDSURF%YSP_CID)
!--------------------------------------------------------------------------

!**----------------------------------------------------------------------------
!**   1.    Initialisations.
!**         ---------------

IFLD=5
ISBA=YSP_CID%NUMFLDS-IFLD+1

IPROLEC=1

NLISSEW = MIN(NLISSEW+1,3)

WRITE(NULOUT,*) '   '
WRITE(NULOUT,*) 'ECRITURE DES INCREMENTS DE CONTENU EN EAU DU SOL'
WRITE(NULOUT,*) ' NOMBRE DE RESEAUX : ',NLISSEW

!**----------------------------------------------------------------------------
!**   2.    Recuperation des champs a ecrire.
!**         --------------------------------

IST=1
CALL ABOR1('SOMEONE SHOULD CHECK THE FOLLOWING ASIGNMENT/MH')
DO JSTGLO = 1 , NGPTOT , NPROMA
  IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
  IBLK=(JSTGLO-1)/NPROMA+1
  DO JFLD = 1 , IFLD
    DO JL = IST , IEND
      ZFIELD(JSTGLO+JL-1,JFLD)=SP_CI(JL,YSP_CI%YCI(ISBA+JFLD-1)%MP0,IBLK)
    ENDDO
  ENDDO
ENDDO

IF ( MYPROC /= IPROLEC ) THEN
  CALL DIWRGRID_SEND(YDGEOMETRY%YRGEM,IPROLEC,IFLD,ZFIELD,1)
ENDIF

!**----------------------------------------------------------------------------
!**   2.    Ecriture dans le fichier par le processeur 1.
!**         --------------------------------------------

IF ( MYPROC == IPROLEC ) THEN

!*    2.1.  initialisations

  IREP = 0
  IARP = 3
  IUNIT= 65

  CLNOMF= 'ICMSH'//CNMEXP(1:4)//'LISSEF '
  CLMESS(1)= ' INCREMENTS A  00h ECRITS'
  CLMESS(2)= ' INCREMENTS A -06h ECRITS'
  CLMESS(3)= ' INCREMENTS A -12h ECRITS'

!*    2.2.  ouverture du fichier 

  CALL FAITOU(IREP,IUNIT,.TRUE.,CLNOMF,'UNKNOWN',.TRUE.,.TRUE.,1,&
   & IARP,IARI,CNMCA)  

!*    2.3.  ecriture de la date

  IDATEF(1)= NCCAA(NINDAT)
  IDATEF(2)= NMM(NINDAT)
  IDATEF(3)= NDD(NINDAT)
  IDATEF(4)= NCTH(NSSSSS)
  IDATEF(5)= (NSSSSS-IDATEF(4)*3600)/60
  IDATEF(6)= 1
  DO JD = 7 , 11
    IDATEF(JD)= 0
  ENDDO
  CALL FANDAR(IREP,IUNIT,IDATEF)

!*    2.4.  attente champs globaux

CALL DIWRGRID_RECV(YDGEOMETRY,IFLD,ZFIELD,1,ZREAL)

!*    2.5.  boucle sur les reseaux

  DO J = 1 , NLISSEW
    ILEC=ISBA-1+J
    CALL FAIENC(IREP,IUNIT,YSP_CI%YCI(ILEC)%CNAME(1:4),0,YSP_CI%YCI(ILEC)%CNAME(5:),&
     & ZREAL(1,J),.FALSE.)  
    WRITE(NULOUT,*) CLMESS(J)
  ENDDO

!*    2.6.  increments de temperature utiles pour l'eau du sol

  IND=4
  ILEC=ISBA-1+IND
  CALL FAIENC(IREP,IUNIT,YSP_CI%YCI(ILEC)%CNAME(1:4),0,YSP_CI%YCI(ILEC)%CNAME(5:),&
   & ZREAL(1,IND),.FALSE.)  
  WRITE(NULOUT,*) YSP_CI%YCI(ILEC)%CNAME,' ECRIT DANS LE FICHIER'

!*    2.7.  increments d'humidite utiles pour l'eau du sol

  IND=5
  ILEC=ISBA-1+IND
  CALL FAIENC(IREP,IUNIT,YSP_CI%YCI(ILEC)%CNAME(1:4),0,YSP_CI%YCI(ILEC)%CNAME(5:),&
   & ZREAL(1,IND),.FALSE.)  
  WRITE(NULOUT,*) YSP_CI%YCI(ILEC)%CNAME,' ECRIT DANS LE FICHIER'

!*    2.8.  fin

  CALL FAIRME(IREP,IUNIT,'KEEP')

ENDIF

!**----------------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CAEINCW',1,ZHOOK_HANDLE)
END SUBROUTINE CAEINCW

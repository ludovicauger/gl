      SUBROUTINE COMBI_STAT(NRPERT)
!
!**** *COMBI_STAT*   COMBI tool
!
!     Purpose.
!     --------
!          This subroutine computes the coefficient to be used in the Singular 
!          Vectors combination in the PEACE framework.
!
!**   Interface.
!     ----------
!        *CALL* *COMBI_STAT(..)

!        Explicit arguments :
!        --------------------
!        OUTPUT:
!          PCOEFF : coefficient to be used in the SVs combination.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        PEACE documentation.

!     Author.
!     -------
!        J. NICOLAU (METEO FRANCE/DPREVI/COMPAS/P) 

!     Modifications.
!     --------------
!        Original : DECEMBER 2004.
!        Janvier 2007 : C. Labadie - redefinition des types selon ARPEGE
!                                    passage en implicit none
!        Aout 2007 : L. Descamps - introduction du calcul d un deuxieme 
!                                    coefficient pour le breeding
!  ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!  ------------------------------------------------------------------
IMPLICIT NONE
      INTEGER(KIND=JPIM),PARAMETER               :: JPACK=280000
      INTEGER(KIND=JPIM),PARAMETER               :: NPMAX=25000,NPOINT=17676
      INTEGER(KIND=JPIM),PARAMETER               :: NVAR=5
      INTEGER(KIND=JPIM),INTENT(IN)              :: NRPERT
      INTEGER(KIND=JPIM)                         :: ISEC0(2)
      INTEGER(KIND=JPIM)                         :: ISEC1(1024)
      INTEGER(KIND=JPIM)                         :: ISEC2(1024)
      INTEGER(KIND=JPIM)                         :: ISEC3(2)
      INTEGER(KIND=JPIM)                         :: ISEC4(512)
      INTEGER(KIND=JPIM)                         :: INBUFF(JPACK)
      INTEGER(KIND=JPIM)                         :: IFILE, JCOUNT,TEST !FILEW,
      INTEGER(KIND=JPIM)                         :: KRET,LENOUT
      INTEGER(KIND=JPIM)                         :: IERR,ILENB
      INTEGER(KIND=JPIM)                         :: IPUNP,IWORD
      INTEGER(KIND=JPIM)                         :: NBVECT,NBPERT,MYER
      INTEGER(KIND=JPIM)                         :: NBCL,MYERT,TYPNIV,NBRUN
      INTEGER(KIND=JPIM)                         :: JLEV,JVAR,JRUN,JPOINT,JP
      INTEGER(KIND=JPIM),DIMENSION(NVAR)         :: NBLEV,NBLEVL,NLEVMAX
      REAL(KIND=JPRB)                            :: ZSEC2(512)
      REAL(KIND=JPRB)                            :: ZSEC3(2)
      REAL(KIND=JPRB)                            :: PCOEFF
      REAL(KIND=JPRB)                            :: RCT,RCU,RCV,RCP
      REAL(KIND=JPRB)                            :: RCOEFFMAX
      REAL(KIND=JPRB)                            :: XTAB(NPMAX),SIGMAP(NPMAX)
      REAL(KIND=JPRB)                            :: MOYP(NPMAX),DISPP(NPMAX)
      CHARACTER*1                                :: YOPER
      CHARACTER*3                                :: CPER
      CHARACTER (LEN=9)                          :: ficout
      CHARACTER (LEN=15)                         :: mform
!     ------------------------------------------------------------------      
      REAL(KIND=JPRB), ALLOCATABLE               :: P(:,:),PERTP(:,:)
      REAL(KIND=JPRB), ALLOCATABLE               :: U(:,:,:),V(:,:,:),T(:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE               :: MOYU(:,:),MOYV(:,:),MOYT(:,:)
      REAL(KIND=JPRB), ALLOCATABLE               :: DISPU(:,:),DISPV(:,:),DISPT(:,:)
      REAL(KIND=JPRB), ALLOCATABLE               :: PERTU(:,:,:),PERTV(:,:,:),PERTT(:,:,:)
      REAL(KIND=JPRB), ALLOCATABLE               :: SIGMAU(:,:),SIGMAV(:,:),SIGMAT(:,:)
      CHARACTER (LEN=100), ALLOCATABLE           :: CNAME(:)
      LOGICAL					 :: LVERB
!     ------------------------------------------------------------------
!
! --------------------------------------------------------------------
#include "abor1.intfb.h"
! --------------------------------------------------------------------
NAMELIST/NAMENS/NBPERT,NBLEV,NBLEVL,NLEVMAX,NBVECT,LVERB
NAMELIST/NAMSTAT/RCT,RCU,RCV,RCP,RCOEFFMAX
!
LVERB=.FALSE.

OPEN(4,FILE='namcombi')
REWIND (4)
READ(4,NAMENS)
READ(4,NAMSTAT)
CLOSE (4)
!
NBRUN=2*NBPERT+1
!
ALLOCATE(CNAME(0:NBRUN))
ALLOCATE(U(NBRUN,NBLEVL(2),NPMAX))
ALLOCATE(V(NBRUN,NBLEVL(2),NPMAX))
ALLOCATE(T(NBRUN,NBLEVL(2),NPMAX)) 
ALLOCATE(P(NBRUN,NPMAX))
ALLOCATE(MOYU(NBLEVL(2),NPMAX))
ALLOCATE(MOYV(NBLEVL(2),NPMAX))
ALLOCATE(MOYT(NBLEVL(2),NPMAX))
ALLOCATE(DISPU(NBLEVL(2),NPMAX))
ALLOCATE(DISPV(NBLEVL(2),NPMAX))
ALLOCATE(DISPT(NBLEVL(2),NPMAX))
ALLOCATE(PERTU((NBPERT+1),NBLEVL(2),NPMAX))
ALLOCATE(PERTV((NBPERT+1),NBLEVL(2),NPMAX))
ALLOCATE(PERTT((NBPERT+1),NBLEVL(2),NPMAX))
ALLOCATE(PERTP((NBPERT+1),NPMAX))
ALLOCATE(SIGMAU(NBLEVL(2),NPMAX))
ALLOCATE(SIGMAV(NBLEVL(2),NPMAX))
ALLOCATE(SIGMAT(NBLEVL(2),NPMAX))
U=0.0_JPRB
V=0.0_JPRB
T=0.0_JPRB
P=0.0_JPRB
MOYU=0.0_JPRB
MOYV=0.0_JPRB
MOYT=0.0_JPRB
DISPU=0.0_JPRB
DISPV=0.0_JPRB
DISPT=0.0_JPRB
PERTU=0.0_JPRB
PERTV=0.0_JPRB
PERTT=0.0_JPRB
PERTP=0.0_JPRB
SIGMAU=0.0_JPRB
SIGMAV=0.0_JPRB
SIGMAT=0.0_JPRB
!
CNAME(0)="sigma"
MYER=0_JPIM
IF(NRPERT==1) THEN
  NBCL=NBPERT+1
ELSE
  NBCL=NBRUN
ENDIF

DO JRUN=1, NBCL
  WRITE(CPER,FMT='(I3.3)') JRUN-1
  IF(NRPERT==1) THEN
    CNAME(JRUN)='ICLR_'//TRIM(ADJUSTL(CPER))//'.grb'
  ELSE
    CNAME(JRUN)='BMLR_'//TRIM(ADJUSTL(CPER))//'.grb'
  ENDIF
  print*,JRUN,"  ",CNAME(JRUN)
ENDDO
!
PRINT*,"ENTRE STAT"

DO JRUN=0, NBCL
  CALL PBOPEN(IFILE,CNAME(JRUN),'R',KRET)
  IF(KRET/=0) THEN
    print*,'pb ouverture fichier code retour = ',KRET,CNAME(JRUN)
    CALL PBCLOSE(IFILE, KRET)
    PRINT*,"ERR PBOPEN"
    CALL ABOR1('ERREUR : PBOPEN')
    STOP 
  ENDIF
  print*,JRUN,"  ",CNAME(JRUN)
  ILENB = JPACK
  IPUNP = JPACK * 4
  ILENB = ILENB*4
  JCOUNT = 0_JPIM
  PRINT*,"KRET",KRET
  DO
    JCOUNT=JCOUNT+1
      CALL PBGRIB( IFILE, INBUFF, ILENB, LENOUT, KRET )
      IF(KRET<0) THEN
        IF(KRET==-1) THEN
           PRINT*,"LEC TERMINEE - NB CHMPS LUS = ",JCOUNT
	   EXIT
        ELSE
           PRINT*,"ERREUR SUR FICH NUM",JRUN
           PRINT*,"ERREUR SUR CHAMP NUM",JCOUNT
           MYER=-1_JPIM
           EXIT
        ENDIF
      ENDIF
      YOPER = 'D'
      IERR = 1_JPIM
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,&
     &ZSEC3,ISEC4,XTAB,IPUNP,INBUFF,ILENB,&
     &IWORD,YOPER,IERR)
     
     
     IF(IERR==-6) THEN
         PRINT*,"OK",JCOUNT
     ENDIF

      JLEV=ISEC1(8)
     IF(IERR>0) THEN
       PRINT*,"ERR GRIBEX CHAMP",JCOUNT
       PRINT*,"ERR GRIBEX NIV",JLEV
       PRINT*,"ERR GRIBEX FILE",CNAME(JRUN)
       MYER=-1_JPIM
       EXIT
     ENDIF
      TYPNIV=ISEC1(7)
      
      
      SELECT CASE (ISEC1(6))
        CASE (33,131)
          IF ( JRUN == 0 ) THEN
            SIGMAU(JLEV,:)=XTAB
          ELSE
            U(JRUN,JLEV,:)=XTAB
          ENDIF
	  
        CASE (34,132)
          IF ( JRUN == 0 ) THEN
            SIGMAV(JLEV,:)=XTAB
          ELSE
            V(JRUN,JLEV,:)=XTAB
          ENDIF
	  
        CASE (11,130)
          IF ( JRUN == 0 ) THEN
            SIGMAT(JLEV,:)=XTAB
          ELSE
            T(JRUN,JLEV,:)=XTAB
          ENDIF
	 
        CASE (2)
          P(JRUN,:)=0
          WHERE ( XTAB > 0 ) P(JRUN,:)=LOG(XTAB)
        CASE (152)
          IF ( JRUN == 0 ) THEN
            SIGMAP(:)=XTAB
          ELSE
            P(JRUN,:)=XTAB
          ENDIF
		
      END SELECT
  ENDDO
  CALL PBCLOSE(IFILE, KRET)
  IF(MYER< 0) THEN
    PRINT*,"ERR PBGRIB"
    CALL ABOR1('ERREUR : PBGRIB')
    STOP 
  ELSE
    PRINT*,"FIC",JRUN,"NB CH",JCOUNT
  ENDIF
ENDDO


!
!
!   Perturbations
!   -------------
!
IF(NRPERT==1) THEN
  DO JRUN=2, NBPERT+1
    PERTU(JRUN,:,:)=U(1,:,:)-U(JRUN,:,:)
    PERTV(JRUN,:,:)=V(1,:,:)-V(JRUN,:,:)
    PERTT(JRUN,:,:)=T(1,:,:)-T(JRUN,:,:)
    PERTP(JRUN,:)=P(1,:)-P(JRUN,:)
  ENDDO
ELSE
  NBCL=0
  DO JRUN=2, NBRUN-1,2
    PERTU((JRUN-NBCL),:,:)=0.5*(U(JRUN,:,:)-U(JRUN+1,:,:))
    PERTV((JRUN-NBCL),:,:)=0.5*(V(JRUN,:,:)-V(JRUN+1,:,:))
    PERTT((JRUN-NBCL),:,:)=0.5*(T(JRUN,:,:)-T(JRUN+1,:,:))
    PERTP((JRUN-NBCL),:)=0.5*(P(JRUN,:)-P(JRUN+1,:))
    NBCL=NBCL+1
  ENDDO
ENDIF
  



!
!   Traitement
!   ----------
!
TEST=0_JPIM
IF(NRPERT==1) THEN
  PCOEFF=RCOEFFMAX
ELSE
  PCOEFF=1.0_JPRB
ENDIF

DO WHILE ( TEST==0 )
  TEST=1_JPIM
  print*,'PCOEFF=',PCOEFF
  JPOINT=0_JPIM
  DISPU=0.0_JPRB
  DISPV=0.0_JPRB
  DISPT=0.0_JPRB
  DISPP=0.0_JPRB
!
! Perturbations positives


!
  DO JRUN=2, NBPERT+1
    U(JRUN,:,:)=U(1,:,:)+PCOEFF*PERTU(JRUN,:,:)
    V(JRUN,:,:)=V(1,:,:)+PCOEFF*PERTV(JRUN,:,:)
    T(JRUN,:,:)=T(1,:,:)+PCOEFF*PERTT(JRUN,:,:)
    P(JRUN,:)=P(1,:)+PCOEFF*PERTP(JRUN,:)
  ENDDO
!
! Perturbations negatives
!
  DO JRUN=NBPERT+2, NBRUN
    U(JRUN,:,:)=U(1,:,:)-PCOEFF*PERTU((JRUN-NBPERT),:,:)
    V(JRUN,:,:)=V(1,:,:)-PCOEFF*PERTV((JRUN-NBPERT),:,:)
    T(JRUN,:,:)=T(1,:,:)-PCOEFF*PERTT((JRUN-NBPERT),:,:)
    P(JRUN,:)=P(1,:)-PCOEFF*PERTP((JRUN-NBPERT),:)
  ENDDO
  
  
  JPOINT=0_JPIM 
  MYER=0_JPIM
  MYERT=0_JPIM
  PRINT*,"MYER",MYER
  DO JP=1,NPOINT
      JPOINT=JPOINT+1_JPIM
      DO JLEV=1,NBLEVL(2)
        MOYU(JLEV,JPOINT)=SUM(U(1:NBRUN,JLEV,JP))/NBRUN
        MOYV(JLEV,JPOINT)=SUM(V(1:NBRUN,JLEV,JP))/NBRUN
        MOYT(JLEV,JPOINT)=SUM(T(1:NBRUN,JLEV,JP))/NBRUN
        DISPU(JLEV,JPOINT)=SQRT(SUM((MOYU(JLEV,JPOINT)-U(:,JLEV,JP))**2)/NBRUN)
        DISPV(JLEV,JPOINT)=SQRT(SUM((MOYV(JLEV,JPOINT)-V(:,JLEV,JP))**2)/NBRUN)
        DISPT(JLEV,JPOINT)=SQRT(SUM((MOYT(JLEV,JPOINT)-T(:,JLEV,JP))**2)/NBRUN)
	
		
        IF ( DISPT(JLEV,JPOINT) > RCT*SIGMAT(JLEV,JPOINT) ) THEN
          IF(LVERB) THEN
	    print*,'T trop fort',' ',JP,' ',JLEV,' ',DISPT(JLEV,JPOINT),'  ',RCT*SIGMAT(JLEV,JPOINT)
          ENDIF
          TEST=0_JPIM
          MYERT=1_JPIM
        ENDIF
        IF ( DISPU(JLEV,JPOINT) > RCU*SIGMAU(JLEV,JPOINT) ) THEN
          IF(LVERB) THEN
            print*,'U trop fort',' ',JP,' ',JLEV,' ',DISPU(JLEV,JPOINT),'  ',RCU*SIGMAU(JLEV,JPOINT)
          ENDIF
          TEST=0_JPIM
          MYERT=1_JPIM
        ENDIF
        IF ( DISPV(JLEV,JPOINT) > RCV*SIGMAV(JLEV,JPOINT) ) THEN
          IF(LVERB) THEN
            print*,'V trop fort',' ',JP,' ',JLEV,' ',DISPV(JLEV,JPOINT),'  ',RCV*SIGMAV(JLEV,JPOINT)
          ENDIF
          TEST=0_JPIM
          MYERT=1_JPIM
        ENDIF
      ENDDO
!      print*,'max DISPU=',maxval(DISPU),'  max sig=',maxval(RCU*SIGMAU)
      MOYP(JPOINT)=SUM(P(1:NBRUN,JP))/NBRUN
      DISPP(JPOINT)=SQRT(SUM((MOYP(JPOINT)-P(:,JP))**2)/NBRUN)
      IF ( DISPP(JPOINT) > RCP*SIGMAP(JPOINT) ) THEN
        IF(LVERB) THEN
          print*,'P trop fort',' ',JP,' ',JLEV,' ',DISPP(JPOINT),'  ',RCP*SIGMAP(JPOINT)
        ENDIF
        TEST=0_JPIM
        MYERT=1_JPIM
      ENDIF
      IF(MYERT==1) THEN
        MYER=MYER+1
        MYERT=0_JPIM
      ENDIF
!    ENDIF
  ENDDO
  IF ( TEST==0 ) THEN
    IF(PCOEFF>1.0) THEN
      PCOEFF=PCOEFF-1.0_JPRB
      IF(PCOEFF<7.0) THEN
        TEST=1_JPIM
      ENDIF
    ELSE
      IF(MYER>=5000) THEN
        PCOEFF=PCOEFF*0.5_JPRB
      ELSE
        IF(MYER>=500) THEN
          PCOEFF=PCOEFF*0.75_JPRB
        ELSE
          PCOEFF=PCOEFF*0.9_JPRB
        ENDIF
      ENDIF
      IF(PCOEFF<0.05) THEN
         TEST=1_JPIM
      ENDIF
    ENDIF
  ENDIF
ENDDO

IF(PCOEFF>=10.0) THEN
  mform='(T4,a8,f5.2,a1)'
ELSE
  mform='(T4,a8,f4.2,a1)'
ENDIF
OPEN(4,FILE='N_namcombi',POSITION='append')
!write(4,'(a7)')'&NAMCOEFF'
IF(NRPERT==1) THEN
  PRINT*,"POUR VS",PCOEFF
  write(4,'(T2,a10)')'&NAMCOEFVS'
  write(4,FMT=mform)'RCOEFVS=',PCOEFF,','
  write(4,'(a1)')"/"
ELSE
  PRINT*,"POUR BM",PCOEFF
  write(4,'(T2,a10)')'&NAMCOEFBM'
  write(4,FMT=mform)'RCOEFBM=',PCOEFF,','
  write(4,'(a1)')"/"
ENDIF
CLOSE(4)
  print*,'Fin COMBI_STAT'
END 

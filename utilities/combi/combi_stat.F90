      SUBROUTINE STAT(PCOEFF) 
!
!**** *STAT*   COMBI tool
!
!     Purpose.
!     --------
!          This subroutine computes the coefficient to be used in the Singular 
!          Vectors combination in the PEACE framework.
!
!**   Interface.
!     ----------
!        *CALL* *STAT(..)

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
!                                    rajout de l'appel a ABOR1
!  ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!  ------------------------------------------------------------------
IMPLICIT NONE

      INTEGER(KIND=JPIM),PARAMETER               :: JPACK=280000
      INTEGER(KIND=JPIM),PARAMETER               :: NPMAX=2000,NPOINT=1784
      INTEGER(KIND=JPIM),PARAMETER               :: NVAR=5,NVARL=4
      INTEGER(KIND=JPIM),DIMENSION(13),PARAMETER :: P1=(/36,76,122,174,232&
                                                        &,294,358,422,486&
                                                        &,550,614,678,742/)
      INTEGER(KIND=JPIM),DIMENSION(13),PARAMETER :: P2=(/53,94,142,197,257&
                                                       &,321,385,449,513&
                                                       &,577,641,705,769/)
      INTEGER(KIND=JPIM)                         :: ISEC0(2)
      INTEGER(KIND=JPIM)                         :: ISEC1(60)
      INTEGER(KIND=JPIM)                         :: ISEC2(384)
      INTEGER(KIND=JPIM)                         :: ISEC3(2)
      INTEGER(KIND=JPIM)                         :: ISEC4(42)
      INTEGER(KIND=JPIM)                         :: INBUFF(JPACK)
      INTEGER(KIND=JPIM)                         :: KRET,LENOUT
      INTEGER(KIND=JPIM)                         :: IERR,ILENB
      INTEGER(KIND=JPIM)                         :: IPUNP,IWORD
      INTEGER(KIND=JPIM)                         :: IFILE,JCOUNT,TEST !FILEW,
      INTEGER(KIND=JPIM)                         :: NBVECT,NBPERT,NBRUN
      INTEGER(KIND=JPIM)                         :: JLEV,JVAR,JRUN,JPOINT,JP
      INTEGER(KIND=JPIM),DIMENSION(NVAR)         :: NBLEV,NBLEVL
      REAL(KIND=JPRB)                            :: ZSEC2(96)
      REAL(KIND=JPRB)                            :: ZSEC3(2)
      REAL(KIND=JPRB),INTENT(OUT)                :: PCOEFF
      REAL(KIND=JPRB)                            :: RCT,RCU,RCV,RCP
      REAL(KIND=JPRB)                            :: RCOEFFMAX
      REAL(KIND=JPRB)                            :: XTAB(NPMAX),SIGMAP(NPMAX)
      REAL(KIND=JPRB)                            :: MOYP(NPMAX),DISPP(NPMAX)
      CHARACTER*1                                :: YOPER
      CHARACTER*3                                :: CPER

!     ------------------------------------------------------------------      
      REAL(KIND=JPRB),ALLOCATABLE                :: P(:,:),PERTP(:,:)
      REAL(KIND=JPRB),ALLOCATABLE                :: U(:,:,:),V(:,:,:),T(:,:,:)
      REAL(KIND=JPRB),ALLOCATABLE                :: MOYU(:,:),MOYV(:,:),MOYT(:,:)
      REAL(KIND=JPRB),ALLOCATABLE                :: DISPU(:,:),DISPV(:,:),DISPT(:,:)
      REAL(KIND=JPRB),ALLOCATABLE                :: PERTU(:,:,:),PERTV(:,:,:),PERTT(:,:,:)
      REAL(KIND=JPRB),ALLOCATABLE                :: SIGMAU(:,:),SIGMAV(:,:),SIGMAT(:,:)
      CHARACTER (LEN=100),ALLOCATABLE            :: CNAME(:)
      
!     ------------------------------------------------------------------
NAMELIST/NAMENS/NBPERT,NBVECT,NBLEV,NBLEVL
NAMELIST/NAMSTAT/RCT,RCU,RCV,RCP,RCOEFFMAX
!
OPEN(4,FILE='namcombi')
REWIND (4)
READ(4,NAMENS)
READ(4,NAMSTAT)
CLOSE (4)
!
NBRUN=2*NBPERT+1
!
ALLOCATE(CNAME(0:NBPERT+1))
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
ALLOCATE(PERTU(NBRUN,NBLEVL(2),NPMAX))
ALLOCATE(PERTV(NBRUN,NBLEVL(2),NPMAX))
ALLOCATE(PERTT(NBRUN,NBLEVL(2),NPMAX))
ALLOCATE(PERTP(NBRUN,NPMAX))
ALLOCATE(SIGMAU(NBLEVL(2),NPMAX))
ALLOCATE(SIGMAV(NBLEVL(2),NPMAX))
ALLOCATE(SIGMAT(NBLEVL(2),NPMAX))
!
CNAME(0)="sigma"
DO JRUN=1, NBPERT+1
  WRITE(CPER,FMT='(I3.3)') JRUN-1
  CNAME(JRUN)='ICLR_'//TRIM(ADJUSTL(CPER))//'.grb'
  print*,JRUN,"  ",CNAME(JRUN)
ENDDO
!
DO JRUN=0, NBPERT+1
  CALL PBOPEN(IFILE,CNAME(JRUN),'R',KRET)
  print*,JRUN,"  ",CNAME(JRUN)
  ILENB = JPACK
  IPUNP = JPACK * 4
  ILENB = ILENB*4
  JCOUNT = 0_JPIM
  DO JVAR=1,NVARL
    DO JLEV=1,NBLEVL(JVAR)
      CALL PBGRIB( IFILE, INBUFF, ILENB, LENOUT, KRET )
      YOPER = 'D'
      IERR = 1_JPIM
      CALL GRIBEX (ISEC0,ISEC1,ISEC2,ZSEC2,ISEC3,&
     &ZSEC3,ISEC4,XTAB,IPUNP,INBUFF,ILENB,&
     &IWORD,YOPER,IERR)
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
          P(JRUN,:)=0.0_JPRB
          WHERE ( XTAB > 0 ) P(JRUN,:)=LOG(XTAB)
        CASE (152)
          IF ( JRUN == 0 ) THEN
            SIGMAP(:)=XTAB
          ELSE
            P(JRUN,:)=XTAB
          ENDIF
      END SELECT
    ENDDO
  ENDDO
  CALL PBCLOSE(IFILE, KRET)
ENDDO
!
!
!   Perturbations
!   -------------
!
DO JRUN=2, NBPERT+1
  PERTU(JRUN,:,:)=U(1,:,:)-U(JRUN,:,:)
  PERTV(JRUN,:,:)=V(1,:,:)-V(JRUN,:,:)
  PERTT(JRUN,:,:)=T(1,:,:)-T(JRUN,:,:)
  PERTP(JRUN,:)=P(1,:)-P(JRUN,:)
ENDDO
!
!   Traitement
!   ----------
!
TEST=0_JPIM
PCOEFF=RCOEFFMAX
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
    U(JRUN,:,:)=U(1,:,:)-PCOEFF*PERTU(JRUN,:,:)
    V(JRUN,:,:)=V(1,:,:)-PCOEFF*PERTV(JRUN,:,:)
    T(JRUN,:,:)=T(1,:,:)-PCOEFF*PERTT(JRUN,:,:)
    P(JRUN,:)=P(1,:)-PCOEFF*PERTP(JRUN,:)
  ENDDO
  DO JP=1,NPOINT
    IF ( ( JP .GT. P1(1) .AND. JP .LT. P2(1) ) .OR. &
   & ( JP .GT. P1(2) .AND. JP .LT. P2(2) ) .OR. &
   & ( JP .GT. P1(3) .AND. JP .LT. P2(3) ) .OR. &
   & ( JP .GT. P1(4) .AND. JP .LT. P2(4) ) .OR. &
   & ( JP .GT. P1(5) .AND. JP .LT. P2(5) ) .OR. &
   & ( JP .GT. P1(6) .AND. JP .LT. P2(6) ) .OR. &
   & ( JP .GT. P1(7) .AND. JP .LT. P2(7) ) .OR. &
   & ( JP .GT. P1(8) .AND. JP .LT. P2(8) ) .OR. &
   & ( JP .GT. P1(9) .AND. JP .LT. P2(9) ) .OR. &
   & ( JP .GT. P1(10) .AND. JP .LT. P2(10) ) .OR. &
   & ( JP .GT. P1(11) .AND. JP .LT. P2(11) ) .OR. &
   & ( JP .GT. P1(12) .AND. JP .LT. P2(12) ) .OR. &
   & ( JP .GT. P1(13) .AND. JP .LT. P2(13) ) ) THEN
      JPOINT=JPOINT+1_JPIM
      DO JLEV=1,NBLEVL(2)
        MOYU(JLEV,JPOINT)=SUM(U(1:NBRUN,JLEV,JP))/NBRUN
        MOYV(JLEV,JPOINT)=SUM(V(1:NBRUN,JLEV,JP))/NBRUN
        MOYT(JLEV,JPOINT)=SUM(T(1:NBRUN,JLEV,JP))/NBRUN
        DISPU(JLEV,JPOINT)=SQRT(SUM((MOYU(JLEV,JPOINT)-U(:,JLEV,JP))**2)/NBRUN)
        DISPV(JLEV,JPOINT)=SQRT(SUM((MOYV(JLEV,JPOINT)-V(:,JLEV,JP))**2)/NBRUN)
        DISPT(JLEV,JPOINT)=SQRT(SUM((MOYT(JLEV,JPOINT)-T(:,JLEV,JP))**2)/NBRUN)
        IF ( DISPT(JLEV,JPOINT) > RCT*SIGMAT(JLEV,JPOINT) ) THEN
          print*,'T trop fort',' ',JP,' ',JLEV,' ',DISPT(JLEV,JPOINT),'  ',RCT*SIGMAT(JLEV,JPOINT)
          TEST=0_JPIM
        ENDIF
        IF ( DISPU(JLEV,JPOINT) > RCU*SIGMAU(JLEV,JPOINT) ) THEN
          print*,'U trop fort',' ',JP,' ',JLEV,' ',DISPU(JLEV,JPOINT),'  ',RCU*SIGMAU(JLEV,JPOINT)
          TEST=0_JPIM
        ENDIF
        IF ( DISPV(JLEV,JPOINT) > RCV*SIGMAV(JLEV,JPOINT) ) THEN
          print*,'V trop fort',' ',JP,' ',JLEV,' ',DISPV(JLEV,JPOINT),'  ',RCV*SIGMAV(JLEV,JPOINT)
          TEST=0_JPIM
        ENDIF
      ENDDO
!      print*,'max DISPU=',maxval(DISPU),'  max sig=',maxval(RCU*SIGMAU)
      MOYP(JPOINT)=SUM(P(1:NBRUN,JP))/NBRUN
      DISPP(JPOINT)=SQRT(SUM((MOYP(JPOINT)-P(:,JP))**2)/NBRUN)
      IF ( DISPP(JPOINT) > RCP*SIGMAP(JPOINT) ) THEN
        print*,'P trop fort',' ',JP,' ',JLEV,' ',DISPP(JPOINT),'  ',RCP*SIGMAP(JPOINT)
        TEST=0_JPIM
      ENDIF
    ENDIF
  ENDDO
  IF ( TEST==0 ) THEN
    PCOEFF=PCOEFF-1_JPRB
  ENDIF
ENDDO
  print*,'Fin STAT'
END 

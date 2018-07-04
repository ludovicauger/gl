SUBROUTINE ReadJBDAT96

use iso_c_binding, only : c_double, c_int

use mod_kons, only : jprb, jpim, jprm, RPI
use mod_luio , only : nout, dumpluo 
use mod_mpi, only : myproc  
use mod_domain, only : nsmax, nmsmax, nlevmod 
use mod_radar, only : rdnam

use mod_jb, only : REDNMC, ZFCOVTPS, ZFCOVQ, ZFCOVP, ZFCOVD
use mod_jb, only : ZFGEVECS_P, ZFGEVECS_D, ZFGEVALS_P, ZFGEVALS_D
use mod_jb, only : ZFGEHCOR_P, ZFGEHCOR_D, ZFGESTD_P, ZFGESTD_D

IMPLICIT NONE

real(kind=c_double), allocatable :: data(:) 
integer(kind=c_int) :: ndata , iret, itdir 

!  GSA file-specific data
CHARACTER :: CLID*10,CLCOM*70

INTEGER(KIND=JPIM) :: ICHKWD, IDATE, IDIM1, IDIM2, ILENDEF, IMN,&
     & INBMAT, INBSET, IORIG, IPAR1, IPAR2, ISETDIST, &
     & ITIME, ITYPDI1, ITYPDI2, ITYPMAT, &
     & IWEIGHT, IDGL, IDGUX, IDLON, &
     & IDLUX, IFLEVG, IMSMAX, IISMAX, IOMASTER, lunjb, luorec 

REAL(KIND=JPRB) :: ZLAT0, ZLAT1, ZLAT2, ZLON0, ZLON1, ZLON2, ZDUMMY
REAL(KIND=JPRB) :: ZWEIGHT, ZMOVERN, ZVARP, ZVARD 

LOGICAL :: LCORCOSU=.FALSE., ldiagnostics=.TRUE.
LOGICAL :: LLEVI,LLEVN,LLEVZ
INTEGER(KIND=JPIM) :: J1, J2, JN, JJ, ii, jk 

REAL(KIND=JPRB), ALLOCATABLE :: ZPDAT(:), ZCORTPS(:,:),ZCORP(:,:), ZCORD(:,:), ZCORQ(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZEIGVAL(:),  ZEIGVEC(:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSPECP(:,:), ZSPECD(:,:)

!         GSA file header

OPEN(lunjb,FILE='stabal96.cv',FORM='unformatted')
READ(lunjb) CLID
WRITE(nout(myproc),*) 'ReadJBDAT96: GSA ID=',CLID

IF(CLID/='ALADIN98') THEN
print*,'ReadJBDAT96: Bad GSA ID'
call abort
ENDIF

READ(lunjb) CLCOM
WRITE(nout(myproc),*) 'ReadJBDAT96: Description : ',CLCOM
READ(lunjb) IORIG,IDATE,ITIME,INBSET
WRITE(nout(myproc),*) 'ReadJBDAT96: Center=',IORIG,' Date=',IDATE,' Time=',ITIME

!         GSA set 0 header : model geometry definition (LAM case !)

READ(lunjb) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
READ(lunjb) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2

IF (ITYPMAT/=0) THEN
print*,'ReadJBDAT96: No model geometry description'
call abort
ENDIF

IF ((IDIM1/=1).OR.(IDIM2/=13).OR.(IPAR1/=50).OR.(IPAR2/=0)&
     & .OR.(ITYPDI1/=0).OR.(ITYPDI2/=0)) THEN
print*,'ReadJBDAT96: Nonexpected parameters for model geometry description'
call abort
ENDIF

READ(lunjb)
READ(lunjb)

READ(lunjb) ZLON1,ZLAT1,ZLON2,ZLAT2,ZLON0,ZLAT0,&
     & IDGL,IDLON,IDGUX,IDLUX,IISMAX,IMSMAX,IFLEVG,&
     & ICHKWD  

IF(ICHKWD /= 3141592) THEN
print*,'ReadJBDAT96: Bad GSA control word'
call abort
ENDIF

!  1.0 Allocate raw data arrays


IF (IISMAX /= NSMAX .or. IMSMAX /= NMSMAX ) THEN
print*,'ReadJBDAT96: Bad GSA control word'
call abort
ENDIF

! global
ALLOCATE(ZFCOVTPS(nlevmod+1,nlevmod+1,0:NSMAX))
ALLOCATE(ZFCOVQ (nlevmod,nlevmod,0:NSMAX))
ALLOCATE(ZFCOVD (nlevmod,nlevmod,0:NSMAX))
ALLOCATE(ZFCOVP (nlevmod,nlevmod,0:NSMAX))
ALLOCATE( ZPDAT(nlevmod+1) )

   READ(lunjb) INBMAT,IWEIGHT,ITYPMAT,ISETDIST,ILENDEF
   READ(lunjb) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2

   IF ((IDIM1/=IDIM2).OR.(IPAR1/=IPAR2)&
        & .OR.(ITYPDI1/=ITYPDI2)) THEN
   print*,'ReadJBDAT96: Nonsymmetric matrix'
   call abort
   ENDIF

   WRITE(nout(myproc),*) 'ReadJBDAT96: Matrix dimension=',IDIM1

   IF(IDIM1/=nlevmod) THEN
   print*,'ReadJBDAT96: code/data dim mismatch'
   call abort
   ENDIF

   READ(lunjb)
   READ(lunjb)
   IF(ITYPDI1/=1) THEN
   print*,'ReadJBDAT96: Matrix not on pressure levels'
   call abort
   ENDIF

   IF(IPAR1/=4) THEN
   print*,'ReadJBDAT96: Not vorticity in GSA set 1'
   call abort
   ENDIF

   !          GSA set 1: reading vorticity covariance matrices

   DO JN=0,NSMAX
      READ(lunjb) ZDUMMY
      READ(lunjb) ((ZFCOVP(JJ,JK,JN),JJ=1,nlevmod),JK=1,nlevmod),ICHKWD
      IF(ICHKWD /= 3141592) THEN
      print*,'ReadJBDAT96: Bad GSA control word 1'
      call abort
      ENDIF
   ENDDO

   !         GSA set 2 : expecting unbalanced div

   READ(lunjb)
   READ(lunjb) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2

   IF(IPAR1/=12) THEN
   print*,'ReadJBDAT96: Not unbal div in GSA set 2'
   call abort
   ENDIF

   READ(lunjb)
   READ(lunjb)
   DO JN=0,NSMAX
      READ(lunjb) ZDUMMY
      READ(lunjb) ((ZFCOVD(JJ,JK,JN),JJ=1,nlevmod),JK=1,nlevmod),ICHKWD
      IF(ICHKWD /= 3141592) THEN
      print*,'ReadJBDAT96: Bad GSA control word 2'
      call abort
      ENDIF
   ENDDO

   !         GSA set 3 : expecting unbalanced T,lnps with level def

   READ(lunjb)
   READ(lunjb) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2

   IF(IPAR1/=14) THEN
   print*,'ReadJBDAT96: Not unbal T,lnps in GSA set 3'
   call abort
   ENDIF

   IF(IDIM1/=nlevmod+1) THEN
   print*,'ReadJBDAT96: code/data dim mismatch'
   call abort
   ENDIF

   READ(lunjb) (ZPDAT(JJ),JJ=1,IDIM1)
   READ(lunjb)
   WRITE(nout(myproc),*) ' Matrix input p-levs=',ZPDAT(:)
   DO JN=0,NSMAX
      READ(lunjb) ZDUMMY
      READ(lunjb) ((ZFCOVTPS(JJ,JK,JN),JJ=1,nlevmod+1),JK=1,nlevmod+1),ICHKWD
      IF(ICHKWD /= 3141592) THEN
      print*,'ReadJBDAT96: Bad GSA control word 3'
      call abort
      ENDIF
   ENDDO

   !         GSA set 4 : expecting unabalanced q

   READ(lunjb)
   READ(lunjb) IDIM1,IDIM2,IPAR1,IPAR2,ITYPDI1,ITYPDI2

   IF(IPAR1/=17) THEN
   print*,'Not unbal q in GSA set 4'
   call abort
   ENDIF

   READ(lunjb)
   READ(lunjb)
   DO JN=0,NSMAX
      READ(lunjb) ZDUMMY
      READ(lunjb) ((ZFCOVQ(JJ,JK,JN),JJ=1,nlevmod),JK=1,nlevmod),ICHKWD
      IF(ICHKWD /= 3141592) THEN
      print*,'ReadJBDAT96: Bad GSA control word 4'
      call abort
      ENDIF
   ENDDO

   CLOSE(lunjb)

! IF (NPROC > 1) THEN
!    CALL COMMJBDAT(CDJBTYPE,nlevmod,NSMAX,ZPDAT,&
!        & ZFCOVTPS,ZFCOVQ,ZFCOVD,ZFCOVP,ZDUM)  
! ENDIF


!---------------------------------------------------------------------------

!  2. Vertical interpolation
!  no vertical interpolation

WRITE(nout(myproc),*) ' No vertical interpolation of covariances.'

IF (nlevmod/=IFLEVG) THEN
print*,'ReadJBDAT96: Vertical interpolation of Jb-STABAL is not implemented.'  
call abort
ENDIF

!       5.1  Make covariance matrices compactly supported

! IF (LCORCOSU) THEN
!   CALL JBCOMSU(JB_STRUCT%CONFIG%NJBVERB,PCOVTPS,PCOVP,PCOVD,PCOVQ,SIZE(PCOVP,1),SIZE(PCOVP,3)) 
! ENDIF

!        2. Set up error covariance operator

!     Set up main correlation operator (spectral)

!         1.1 Normalize covariances

! local
ALLOCATE(ZCORP   (nlevmod,nlevmod) )
ALLOCATE(ZCORD   (nlevmod,nlevmod) )
ALLOCATE(ZCORQ   (nlevmod,nlevmod) )
ALLOCATE(ZCORTPS (nlevmod+1,nlevmod+1) )

ALLOCATE(ZEIGVEC (nlevmod,nlevmod), ZEIGVAL(nlevmod) )

! global
ALLOCATE(ZFGEVALS_P(nlevmod,0:NSMAX), ZFGEVECS_P(nlevmod,nlevmod,0:NSMAX) )
ALLOCATE(ZFGEVALS_D(nlevmod,0:NSMAX), ZFGEVECS_D(nlevmod,nlevmod,0:NSMAX) )

VERT_LOOP : DO JN=0,NSMAX

  DO J1=1,nlevmod
    DO J2=1,nlevmod
      ZCORP(J1,J2) = ZFCOVP (J1,J2,JN)/SQRT(ZFCOVP(J1,J1,JN)*ZFCOVP(J2,J2,JN))
      ZCORD(J1,J2) = ZFCOVD (J1,J2,JN)/SQRT(ZFCOVD(J1,J1,JN)*ZFCOVD(J2,J2,JN))
      ZCORQ(J1,J2) = ZFCOVQ (J1,J2,JN)/SQRT(ZFCOVQ(J1,J1,JN)*ZFCOVQ(J2,J2,JN))
    ENDDO
  ENDDO

  DO J1=1,nlevmod+1
    DO J2=1,nlevmod+1
      ZCORTPS(J1,J2) = ZFCOVTPS(J1,J2,JN)&
       & /SQRT(ZFCOVTPS(J1,J1,JN)*ZFCOVTPS(J2,J2,JN))
    ENDDO
  ENDDO

  CALL EIGENMD(ZCORP,ZEIGVEC,ZEIGVAL,nlevmod,LLEVI,LLEVN,LLEVZ)
  IF (LLEVI) THEN
    print*, ' ReadJBDAT96: ZCORP has at least one not real eigenvalue.'
    print*, ' for total wavenumber =',JN
  ENDIF
  IF (LLEVN) THEN
    print*, ' ReadJBDAT96: ZCORP has at least one real eigenvalue < 0.'
    print*, ' for total wavenumber =',JN
  ENDIF
  IF (LLEVZ) THEN
    print*, ' ReadJBDAT96: ZCORP has at least one real eigenvalue = 0.'
    print*, ' for total wavenumber =',JN
  ENDIF
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL ABORT

  ZFGEVALS_P(:,JN)=1.0_JPRB/SQRT(ZEIGVAL(:))
  ZFGEVECS_P(:,:,JN) = ZEIGVEC(:,:)

  CALL EIGENMD(ZCORD,ZEIGVEC,ZEIGVAL,nlevmod,LLEVI,LLEVN,LLEVZ)
  IF (LLEVI) THEN
    print*, ' ReadJBDAT96: ZCORD has at least one not real eigenvalue.'
    print*, ' for total wavenumber =',JN
  ENDIF
  IF (LLEVN) THEN
    print*, ' ReadJBDAT96: ZCORD has at least one real eigenvalue < 0.'
    print*, ' for total wavenumber =',JN
  ENDIF
  IF (LLEVZ) THEN
    print*, ' ReadJBDAT96: ZCORD has at least one real eigenvalue = 0.'
    print*, ' for total wavenumber =',JN
  ENDIF
  IF (LLEVI.OR.LLEVN.OR.LLEVZ) CALL ABORT

  ZFGEVALS_D(:,JN)=1.0_JPRB/SQRT(ZEIGVAL(:))
  ZFGEVECS_D(:,:,JN) = ZEIGVEC(:,:)

ENDDO VERT_LOOP 

! Horizontal CORR & standard error profiles 

! local
ALLOCATE(ZSPECP(nlevmod,0:NSMAX), ZSPECD(nlevmod,0:NSMAX))

! global
ALLOCATE(ZFGEHCOR_P(nlevmod,0:NSMAX), ZFGEHCOR_D(nlevmod,0:NSMAX))
ALLOCATE(ZFGESTD_P(nlevmod), ZFGESTD_D(nlevmod))

    ZMOVERN = REAL(NMSMAX,JPRB)/REAL(NSMAX,JPRB)
    REDNMC=1.0_jprb

    DO JJ=1,nlevmod 

    ZVARP=SUM(ZFCOVP (JJ,JJ,:))
    ZVARD=SUM(ZFCOVD (JJ,JJ,:))

    ZSPECP(JJ,:) = ZFCOVP  (JJ,JJ,:)/ZVARP
    ZSPECD(JJ,:) = ZFCOVD  (JJ,JJ,:)/ZVARD 

    ZFGESTD_P(JJ) = REDNMC*SQRT(ZVARP) 
    ZFGESTD_D(JJ) = REDNMC*SQRT(ZVARD)

    ENDDO

    DO JN=0,NSMAX

    IF (JN /= 0 .AND. JN /= NSMAX) THEN
      ZWEIGHT=2.0_JPRB*RPI*JN*ZMOVERN
    ELSEIF (JN == 0) THEN
      ZWEIGHT=RPI*ZMOVERN/4._JPRB
    ELSEIF (JN == NSMAX) THEN
      ZWEIGHT=RPI*(REAL(NSMAX,JPRB)-0.25_JPRB)*ZMOVERN
    ENDIF

    ZFGEHCOR_P(:,JN)= 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPECP(:,JN)/ZWEIGHT ))

    ZFGEHCOR_D(:,JN)= 1.0_JPRB / MAX( 1.E-20_JPRB , SQRT( ZSPECD(:,JN)/ZWEIGHT ))

    ENDDO

    call flush(nout(myproc))

! diagnostics ....

    if (.not. ldiagnostics ) return

    do jk=0,NSMAX

    ZCORP=0.0_jprb
    ZCORD=0.0_jprb

    do jj=1,nlevmod
    do ii=1,nlevmod
    do jn=1,nlevmod
    ZCORP(ii,jj)= ZCORP(ii,jj) + 1.0_jprb/ZFGEVALS_P(jn,jk) * ZFGEVECS_P(ii,jn,jk) * ZFGEVECS_P(jj,jn,jk) 
    ZCORD(ii,jj)= ZCORP(ii,jj) + 1.0_jprb/ZFGEVALS_D(jn,jk) * ZFGEVECS_D(ii,jn,jk) * ZFGEVECS_D(jj,jn,jk) 
    enddo
    enddo
    enddo

    rdnam='XJB'

    jn=nlevmod
        
    luorec=jk+1
    call dumpfield2grads(dumpluo(myproc),luorec,jn,jn,real(ZCORP(1:jn,1:jn),kind=jprm))

    luorec=luorec+nsmax+1
    call dumpfield2grads(dumpluo(myproc),luorec,jn,jn,real(ZCORD(1:jn,1:jn),kind=jprm))

    enddo

    do jn=0,nsmax
    write(nout(myproc),'(A7,X,I6.6,80(X,E22.14))') 'HCORP:k',jn,(1.0_JPRB/ZFGEHCOR_P(jk,jn)**2,jk=1,nlevmod) 
    enddo

    do jn=0,nsmax
    write(nout(myproc),'(A7,X,I6.6,80(X,E22.14))') 'HCORD:k',jn,(1.0_JPRB/ZFGEHCOR_D(jk,jn)**2,jk=1,nlevmod)
    enddo

    do jn=1,nlevmod
    write(nout(myproc),'(A7,I2.2,500(X,E22.14))') 'STD_P:L',jn,ZFGESTD_P(jn),REDNMC
    write(nout(myproc),'(A7,I2.2,500(X,E22.14))') 'STD_D:L',jn,ZFGESTD_D(jn),REDNMC 
    enddo

    ALLOCATE( data(0:NSMAX) )

    ndata=int(nsmax+1,kind=c_int)

    do jn=1,nlevmod

    data(:)=real(1.0_jprb/ZFGEHCOR_P(:,jn)**2,kind=c_double)
    iret=0
    itdir=-1
    call gslw2fftautocov( data, ndata, itdir, iret )
    ZFCOVTPS(jn,nlevmod+1,0:nsmax)=real(data(0:nsmax),kind=jprb)

    data(:)=real(1.0_jprb/ZFGEHCOR_D(:,jn)**2,kind=c_double)
    iret=0
    itdir=-1
    call gslw2fftautocov( data, ndata, itdir, iret )
    ZFCOVTPS(nlevmod+1,jn,0:nsmax)=real(data(0:nsmax),kind=jprb)

    enddo

    do jn=0,nsmax
    write(nout(myproc),'(A8,X,I6.6,80(X,E22.14))') 'HXCORP:k',jn,(ZFCOVTPS(jk,nlevmod+1,jn),jk=1,nlevmod)
    enddo

    do jn=0,nsmax
    write(nout(myproc),'(A8,X,I6.6,80(X,E22.14))') 'HXCORD:k',jn,(ZFCOVTPS(nlevmod+1,jk,jn),jk=1,nlevmod)
    enddo

    
END SUBROUTINE ReadJBDAT96

SUBROUTINE EBALFESTAT(KFLEV,KSMAX,KNMSMAX,KLEN,KMVALUE,KNVALUE,PVOR,PDIV,PT,PSP, &
 & PQ,PQB,PDIVB,PTB,PSPB,PQBPB,PQBDIVU,PQBTPSU,PTBPB,PTBDIVU,PSPBPB,PSPBDIVU, &
 & PFACT1,PSQ,PSDIV,PSTPS) 

!     #########################################################

!         statistical balance,      vor->P   (diagonal matrix for each m
!                      then           P->divb(vertical matrix for each j
!                      then      P,divu->Tb  (vertical matrix for each j
!                      then P,divu,Tpsu->qb  (vertical matrix for each j
!     Input :
!        pvor,pdiv                     vorticity,divergence
!        pq                            humidity
!        fact1(nspec2)                 balance coefficient
!        sdiv(nflev,nflev,0:nsmax)     balance matrices
!        stps(nflev+1,2*nflev,0:nsmax) balance matrices
!        sq(nflev,3*nflev+1,0:nsmax)   balance matrices
!        pqb,pdivb,ptb,pspb            balanced q,div,T,lnps
!        pqbpb,pqbdivu,pqbtpsu         different parts of pqb
!        ptbpb,ptbdivu                 different parts of ptb
!        pspbpb,pspbdivu               different parts of pspb

!       Author : J. Derber ECMWF Oct 96
!       F. Bouttier, Oct 96 : cleaned
!       F. Bouttier, May 97 : added ozone
!       L. Berre   , Jan 98 : adapted to bi-Fourier ALADIN, added humidi
!                             and the different balanced parts
!       T. Montmerle, L. Berre, may 2011: some cleaning
!     ----------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KFLEV, KSMAX, KNMSMAX, KLEN
INTEGER(KIND=JPIM), INTENT(IN) :: KMVALUE(KLEN), KNVALUE(KLEN)
REAL(KIND=JPRB),    INTENT(IN) :: PVOR(KFLEV,KLEN)
REAL(KIND=JPRB),    INTENT(IN) :: PDIV(KFLEV,KLEN)
REAL(KIND=JPRB),    INTENT(IN) :: PT(KFLEV,KLEN)
REAL(KIND=JPRB),    INTENT(IN) :: PSP(KLEN)
REAL(KIND=JPRB),    INTENT(IN) :: PQ(KFLEV,KLEN)
REAL(KIND=JPRB),    INTENT(IN) :: PFACT1(KLEN)
REAL(KIND=JPRB),    INTENT(IN) :: PSQ(KFLEV,3*KFLEV+1,0:KSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: PSDIV(KFLEV,KFLEV,0:KSMAX)
REAL(KIND=JPRB),    INTENT(IN) :: PSTPS(KFLEV+1,2*KFLEV,0:KSMAX)

REAL(KIND=JPRB), INTENT(OUT) :: PDIVB(KFLEV,KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PQB(KFLEV,KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PTB(KFLEV,KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PSPB(KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PQBPB(KFLEV,KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PTBPB(KFLEV,KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PSPBPB(KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PQBDIVU(KFLEV,KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PTBDIVU(KFLEV,KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PQBTPSU(KFLEV,KLEN)
REAL(KIND=JPRB), INTENT(OUT) :: PSPBDIVU(KLEN)

REAL(KIND=JPRB) :: ZPB(KFLEV,KLEN)
REAL(KIND=JPRB) :: ZQU(KFLEV)
REAL(KIND=JPRB) :: ZDIVU(KFLEV)
REAL(KIND=JPRB) :: ZTU(KFLEV)
REAL(KIND=JPRB) :: ZSPU

REAL(KIND=JPRB) :: ZVECT0(KFLEV), ZVECT1(KFLEV)

INTEGER(KIND=JPIM) :: JS,IKSTAR,JLEV
REAL(KIND=JPRB) :: ZKSTAR

REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZHOOK_HANDLE_MATMUL
!------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EBALFESTAT',0,ZHOOK_HANDLE)

!            1. Vort->Pb diagonal balance

DO JS=1, KLEN
  DO JLEV=1,KFLEV
    ZPB(JLEV,JS)=PFACT1(JS)*PVOR(JLEV,JS)
  ENDDO
ENDDO

!           2. Pb,div->divb  and
!              Pb,T,divu->Tb,psb  vertical balance
!              Pb,q,divu,Tpsu->qb vertical balance

! Loop is split for a better parallel load balance

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!$OMP & PRIVATE(JS,ZKSTAR,IKSTAR,ZVECT0,ZVECT1,ZDIVU,ZTU,ZSPU,ZQU,ZHOOK_HANDLE_MATMUL)
DO JS=1, KLEN
  ZKSTAR=REAL(KSMAX,KIND=JPRB)*SQRT( &
   & (REAL(KNVALUE(JS),KIND=JPRB)/REAL(KSMAX,KIND=JPRB))**2 +  &
   & (REAL(KMVALUE(JS),KIND=JPRB)/REAL(KNMSMAX,KIND=JPRB))**2 ) 
   IKSTAR=INT(ZKSTAR)
  IF (( IKSTAR < KSMAX ).AND.( IKSTAR /= 0 )) THEN

    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',0,ZHOOK_HANDLE_MATMUL)
    ZVECT0(:)=MATMUL(PSDIV(:,:,IKSTAR),ZPB(:,JS))
    ZVECT1(:)=MATMUL(PSDIV(:,:,IKSTAR+1),ZPB(:,JS))
    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',1,ZHOOK_HANDLE_MATMUL)
    PDIVB(:,JS)=                                                &
        & (REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*ZVECT0(:) +   &
        & (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*         ZVECT1(:)
    ZDIVU(:)=PDIV(:,JS)-PDIVB(:,JS)

    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',0,ZHOOK_HANDLE_MATMUL)
    ZVECT0(:)=MATMUL(PSTPS(1:KFLEV,1:KFLEV,IKSTAR  ),ZPB(:,JS))
    ZVECT1(:)=MATMUL(PSTPS(1:KFLEV,1:KFLEV,IKSTAR+1),ZPB(:,JS))
    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',1,ZHOOK_HANDLE_MATMUL)
    PTBPB(:,JS)=                                                &
        & (REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*ZVECT0(:) +   &
        & (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*         ZVECT1(:)

    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',0,ZHOOK_HANDLE_MATMUL)
    ZVECT0(:)=MATMUL(PSTPS(1:KFLEV,KFLEV+1:2*KFLEV,IKSTAR  ),ZDIVU(:))
    ZVECT1(:)=MATMUL(PSTPS(1:KFLEV,KFLEV+1:2*KFLEV,IKSTAR+1),ZDIVU(:))
    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',1,ZHOOK_HANDLE_MATMUL)
    PTBDIVU(:,JS)=                                            &
        & (REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*ZVECT0(:) + &
        & (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*         ZVECT1(:)

    PTB(:,JS)=PTBPB(:,JS)+PTBDIVU(:,JS)
    ZTU(:)=PT(:,JS)-PTB(:,JS)

    PSPBPB(JS)=                                                 &
        & (REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*                       &
         & SUM(PSTPS(KFLEV+1,1:KFLEV,IKSTAR  )*ZPB(:,JS))+          &
        & (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*                             &
         & SUM(PSTPS(KFLEV+1,1:KFLEV,IKSTAR+1)*ZPB(:,JS)) 
    PSPBDIVU(JS)=                                               &
        & (REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*                       &
         & SUM(PSTPS(KFLEV+1,KFLEV+1:2*KFLEV,IKSTAR  )*ZDIVU(:))+    &
        & (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*                             &
         & SUM(PSTPS(KFLEV+1,KFLEV+1:2*KFLEV,IKSTAR+1)*ZDIVU(:)) 
    PSPB(JS)=PSPBPB(JS)+PSPBDIVU(JS)
    ZSPU=PSP(JS)-PSPB(JS)

    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',0,ZHOOK_HANDLE_MATMUL)
    ZVECT0(:)=MATMUL(PSQ(:,1:KFLEV,IKSTAR  ),ZPB(:,JS))
    ZVECT1(:)=MATMUL(PSQ(:,1:KFLEV,IKSTAR+1),ZPB(:,JS))
    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',1,ZHOOK_HANDLE_MATMUL)
    PQBPB(:,JS)=                                               &
        & (REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*ZVECT0(:) +  &
        & (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*         ZVECT1(:)


    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',0,ZHOOK_HANDLE_MATMUL)
    ZVECT0(:)=MATMUL(PSQ(:,KFLEV+1:2*KFLEV,IKSTAR  ),ZDIVU(:))
    ZVECT1(:)=MATMUL(PSQ(:,KFLEV+1:2*KFLEV,IKSTAR+1),ZDIVU(:))
    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',1,ZHOOK_HANDLE_MATMUL)
    PQBDIVU(:,JS)=                                            &
        & (REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*ZVECT0(:) + &
        & (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*         ZVECT1(:)

    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',0,ZHOOK_HANDLE_MATMUL)
    ZVECT0(:)=MATMUL(PSQ(:,2*KFLEV+1:3*KFLEV,IKSTAR  ),ZTU(:))
    ZVECT1(:)=MATMUL(PSQ(:,2*KFLEV+1:3*KFLEV,IKSTAR+1),ZTU(:))
    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',1,ZHOOK_HANDLE_MATMUL)
    PQBTPSU(:,JS)=                                            &
        & (REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*ZVECT0(:) + &
        & (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*         ZVECT1(:) + &
        & (REAL(IKSTAR,KIND=JPRB)+1.0_JPRB-ZKSTAR)*            &
                & PSQ(:,3*KFLEV+1,IKSTAR  )*ZSPU+               &
        & (ZKSTAR-REAL(IKSTAR,KIND=JPRB))*                     &
                & PSQ(:,3*KFLEV+1,IKSTAR+1)*ZSPU 
    PQB(:,JS)=PQBPB(:,JS)+PQBDIVU(:,JS)+PQBTPSU(:,JS)
    ZQU(:)=PQ(:,JS)-PQB(:,JS)

  ENDIF
ENDDO
!$OMP END PARALLEL DO

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &
!$OMP & PRIVATE(JS,ZKSTAR,IKSTAR,ZVECT0,ZVECT1,ZDIVU,ZTU,ZSPU,ZQU,ZHOOK_HANDLE_MATMUL)
DO JS=1, KLEN
  ZKSTAR=REAL(KSMAX,KIND=JPRB)*SQRT( &
   & (REAL(KNVALUE(JS),KIND=JPRB)/REAL(KSMAX,KIND=JPRB))**2 +  &
   & (REAL(KMVALUE(JS),KIND=JPRB)/REAL(KNMSMAX,KIND=JPRB))**2 ) 
   IKSTAR=INT(ZKSTAR)
  IF (.NOT.(( IKSTAR < KSMAX ).AND.( IKSTAR /= 0 ))) THEN

    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',0,ZHOOK_HANDLE_MATMUL)
    PDIVB(:,JS)=MATMUL(PSDIV(:,:,IKSTAR),ZPB(:,JS))
    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',1,ZHOOK_HANDLE_MATMUL)
    ZDIVU(:)=PDIV(:,JS)-PDIVB(:,JS)

    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',0,ZHOOK_HANDLE_MATMUL)
    PTBPB(:,JS)=MATMUL(PSTPS(1:KFLEV,1:KFLEV,IKSTAR),ZPB(:,JS))
    PTBDIVU(:,JS)=MATMUL(PSTPS(1:KFLEV,KFLEV+1:2*KFLEV,IKSTAR),ZDIVU(:))
    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',1,ZHOOK_HANDLE_MATMUL)
    PTB(:,JS)=PTBPB(:,JS)+PTBDIVU(:,JS)
    ZTU(:)=PT(:,JS)-PTB(:,JS)

    PSPBPB(JS)=                                                 &
         & SUM(PSTPS(KFLEV+1,1:KFLEV,IKSTAR)*ZPB(:,JS)) 
    PSPBDIVU(JS)=                                               &
         & SUM(PSTPS(KFLEV+1,KFLEV+1:2*KFLEV,IKSTAR)*ZDIVU(:)) 
    PSPB(JS)=PSPBPB(JS)+PSPBDIVU(JS)
    ZSPU=PSP(JS)-PSPB(JS)

    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',0,ZHOOK_HANDLE_MATMUL)
    PQBPB(:,JS)=MATMUL(PSQ(:,        1:  KFLEV,IKSTAR),ZPB(:,JS))
    PQBDIVU(:,JS)=MATMUL(PSQ(:,  KFLEV+1:2*KFLEV,IKSTAR),ZDIVU(:))
    ZVECT0(:)=MATMUL(PSQ(:,2*KFLEV+1:3*KFLEV,IKSTAR),ZTU(:))
    IF (LHOOK) CALL DR_HOOK('EBALFESTAT>MATMUL',1,ZHOOK_HANDLE_MATMUL)
    PQBTPSU(:,JS)=ZVECT0(:)+PSQ(:,3*KFLEV+1,IKSTAR)*ZSPU 
    PQB(:,JS)=PQBPB(:,JS)+PQBDIVU(:,JS)+PQBTPSU(:,JS)
    ZQU(:)=PQ(:,JS)-PQB(:,JS)

  ENDIF
ENDDO
!$OMP END PARALLEL DO

IF (LHOOK) CALL DR_HOOK('EBALFESTAT',1,ZHOOK_HANDLE)

END SUBROUTINE EBALFESTAT

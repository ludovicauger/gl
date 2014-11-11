      subroutine mxva(sa,iac,iar,sb,ib,sc,ic,nra,nca)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: IAC
      INTEGER(KIND=JPIM) :: IAR
      INTEGER(KIND=JPIM) :: IB
      INTEGER(KIND=JPIM) :: IC
      INTEGER(KIND=JPIM) :: NRA
      INTEGER(KIND=JPIM) :: NCA
      INTEGER(KIND=JPIM) :: I,J
!RJ-warning F66 feature, overbounds
!RJ turning to assumed size until explicit interfaces (:)
      REAL(KIND=JPRB) :: SA(*)
      REAL(KIND=JPRB) :: SB(*)
      REAL(KIND=JPRB) :: SC(*)
!RJ       dimension sa(1),sb(1),sc(1)
!
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('MXVA',0,ZHOOK_HANDLE)
      if(ic.eq.1 .and. ib.eq.1) then
        sc(1:nra)=0.0
        do j=1,nca
          do i=1,nra
            sc(i)=sc(i)+sa(1+(i-1)*iac+(j-1)*iar)*sb(j)
          enddo
        enddo
      else
        do i=1,nra
          sc(1+(i-1)*ic)=0.0_JPRB
        enddo

        do j=1,nca
!OCL NOVREC
          do i=1,nra
            sc(1+(i-1)*ic)=sc(1+(i-1)*ic)                               &
     &       +sa(1+(i-1)*iac+(j-1)*iar)                                 &
     &       *sb(1+(j-1)*ib)
          enddo
        enddo
      endif
      IF (LHOOK) CALL DR_HOOK('MXVA',1,ZHOOK_HANDLE)
      endsubroutine mxva

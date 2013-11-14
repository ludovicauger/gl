      subroutine mxva(sa,iac,iar,sb,ib,sc,ic,nra,nca)
!AUTOPROMOTE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!
      IMPLICIT NONE
!
      INTEGER :: IAC,IAR,IB,IC,NRA,NCA,I,J
      REAL(KIND=8) :: SA,SB,SC
      dimension sa(1),sb(1),sc(1)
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
          sc(1+(i-1)*ic)=0.0_8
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

      subroutine mxva(sa,iac,iar,sb,ib,sc,ic,nra,nca)
      dimension sa(1),sb(1),sc(1)
C
      if(ic.eq.1 .and. ib.eq.1) then
        sc(1:nra)=0.0
        do j=1,nca
          do i=1,nra
            sc(i)=sc(i)+sa(1+(i-1)*iac+(j-1)*iar)*sb(j)
          enddo
        enddo
      else
        do i=1,nra
          sc(1+(i-1)*ic)=0.0
        enddo
        
        do j=1,nca
!OCL NOVREC
          do i=1,nra
            sc(1+(i-1)*ic)=sc(1+(i-1)*ic)
     &       +sa(1+(i-1)*iac+(j-1)*iar)
     &       *sb(1+(j-1)*ib)
          enddo
        enddo
      endif
      return
      end

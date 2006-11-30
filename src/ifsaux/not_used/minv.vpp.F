      subroutine minv(ab,n,ldba,zscra,det1,tol,m,mode)
      integer n,ldba,m,mode
      real tol,det1
      real ab(ldba,n+m),zscra(2*n)

!     m=0, mode =0 : det(a)
!     m=0, mode!=0 : det(a),             , inv(a)
!     m>0, mode =0 : det(a), x=(inv(a))*b
!     m>0, mode!=0 : det(a), x=(inv(a))*b, inv(a)

      if(m.lt.0) then
        write(0,*) "minv - m < 0 not implemented : ",m
        stop
      endif
      if(ldba.ne.n) then
        write(0,*) "minv - ldba <> n not implemented : ",ldba,n
        stop
      endif

cvj   call dalu(ab,ldba,n,tol,zscra,is,zscra(n+1),ierr)
      call dalu(ab,ldba,n,0.0,zscra,is,zscra(n+1),ierr)
      if(ierr.ne.0) then
        write(0,*) "minv - dalu error : ",ierr
        det1=0.
        return
      endif

      det1=is
      do i=1,n
        det1=det1*ab(i,i)
      enddo

      if(mode.ne.0) then    ! inv(a), puis inv(a)*b

        call dluiv(ab,ldba,n,zscra,ierr)
        if(ierr.ne.0) then
          write(0,*) "minv - dluiv error : ",ierr
          det1=0.
          return
        endif
        do i=1,m
          call dmav(ab,ldba,n,n,ab(1,n+i),zscra(n+1),ierr)
          if(ierr.ne.0) then
            write(0,*) "minv - dmav error : ",ierr
            det1=0.
            return
          endif
          do j=1,n
            ab(j,n+i) = zscra(n+j)
          enddo
        enddo

      else

        do i=1,m
          call dlux(ab(1,n+i),ab,ldba,n,1,zscra,ierr)
          if(ierr.ne.0) then
            write(0,*) "minv - dlux error : ",i,ierr
            det1=0.
            return
          endif
        enddo

      endif

      return
      end

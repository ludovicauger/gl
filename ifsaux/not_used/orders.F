      subroutine orders (imode, iwork, data, index, n,
     &                             ireclth, ikeylth, iradsiz)
c 
c  Cray specific function ORDERS
c    ORDERS is a fixed-length record sort routine.
c
c  The only calls appear to be from modules CAFLGO and CARACO.
c  The call interface is consistent with these 2, but if other
c  calls are located the wordlength of arguments 2 and 3 must
c  be set to 8 bytes.
c
      integer imode, n, ireclth, ikeylth, iradsiz
      integer index(1)
c
c  These array are normally used to contain packed indices so the
c  apparent value may overflow in 4 bytes
c
      integer*8 iwork(1), data(1,1)
c
      if (imode.eq.0) then
        iwork(1) = data(1,1)
        index(1) = 1
c
        do i = 2, n
          j = i
   1      if (data(1,i).ge.iwork(j-1)) then
            iwork(j) = data(1,i)
            index(j) = i 
          else
            iwork(j) = iwork(j-1)
            iwork(j-1) = data(1,i) 
            index(j) = index(j-1)
            index(j-1) = i
            j = j - 1
            if (j.ge.2) goto 1
          endif
        enddo
c
      else
        write(*,*) 'Cray function ORDERS, imode .ne. 0 ; ' 
        write(*,*) '   This version is only available for INTEGER 
     &index sort.'
      endif
c
      return
      end

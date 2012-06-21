      Program obscount
      real x,y(13)
      integer iy(13)
      open(10,form='formatted',status='old',file='obscount_206.out')
      open(12,form='formatted',status='unknown',file='obscount_206.dat')
      do 10 i = 1 , 150
      read(10,*,END=98)x,(iy(j),j=1,13)
      do j = 1 ,13
      y(j) = float(iy(j))
      enddo
      do j = 4,13
      if(y(1).gt.0.)then
       y(j) = 100.*y(j)/y(1)
      else
       y(j) = 0.0
      endif
      enddo
      write(12,120)x,(iy(j),j=1,3),(y(j),j=4,13)
 120  format(1x,F5.2,3(1X,I5),11f5.2)
 10   continue
 98   close(10)
      close(12)
      open(11,form='formatted',status='old',file='obscount_202.out')
      open(13,form='formatted',status='unknown',file='obscount_202.dat')
      do 11 i = 1 , 150
      read(11,*,END=99)x,(iy(j),j=1,13)
      do j = 1 ,13
      y(j) = float(iy(j))
      enddo
      do j = 4,13
      if(y(1).gt.0.)then
       y(j) = 100.*y(j)/y(1)
      else
       y(j) = 0.0
      endif
      enddo
      write(13,120)x,(iy(j),j=1,3),(y(j),j=4,13)
 11   continue
      close(11)
      close(13)
  99  stop
      end

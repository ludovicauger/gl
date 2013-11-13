cat<< EOF >tcpackens.f90
 PROGRAM TCPACKENS
! take average over spectra from file that contains output from
! tcpack.f90 for all dates
! Peter Bechtold 26-03-2012

 integer, parameter::nd=$1,nens=$2
 real :: znorm1(nd,nens), znorm2(nd,nens), znorm3(nd,nens), zw(nd,nens),ze
 integer :: jd,jn
 do jn=1,nens
  do jd=1,nd
   read(7,'(4(f10.5))') zw(jd,jn),znorm1(jd,jn),znorm2(jd,jn),znorm3(jd,jn)
  enddo
 enddo
 ze=real(nens)
 do jd=1,nd
   write(8,'(4(f10.5))') sum(zw(jd,:))/ze,sum(znorm1(jd,:))/ze,&
                       & sum(znorm2(jd,:))/ze,sum(znorm3(jd,:))/ze
 enddo
 END
EOF

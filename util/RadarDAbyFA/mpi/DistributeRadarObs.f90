      subroutine DistributeRadarObs 

      use mod_kons, only : jpim
      use mod_luio, only : nout
      use mod_obs
      use mod_mpi

      implicit none
      
      integer(kind=jpim) :: ireq, jj, it, tag, count, ierror, jtsk, ip1, ip2, ip1min, ip2max 
      logical :: lprint=.FALSE.

      ip1min=999999
      ip2max=-999999
      
      SEND : do it=1,ntrans

      if ( ttable_r(1,it) /= myproc ) cycle SEND 

      tag=3000+it
      jtsk=ttable_r(2,it)-1
      ip1=ptable_r(1,1,it)
! sanity check
      if ( ip1 < ip1min ) ip1min=ip1
      ip2=ptable_r(2,1,it)
      count=ip2-ip1+1
      CALL MPI_SEND(nRADARdata(ip1:ip2),count,MPI_INTEGER,jtsk,tag,MPI_COMM_WORLD,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'nRADARdata: sent from ',myproc,' to  ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror,' ip1,ip2 ',ip1,ip2
      write(nout(myproc),*) 'max nRADARdata=',maxval(nRADARdata(ip1:ip2)),' maxloc=',maxloc(nRADARdata(ip1:ip2))
      write(nout(myproc),*) 'min nRADARdata=',minval(nRADARdata(ip1:ip2)),' minloc=',minloc(nRADARdata(ip1:ip2))
      write(nout(myproc),*) 'sum nRADARdata=',sum(nRADARdata(ip1:ip2))
      endif

      tag=3050+it
      count=(ip2-ip1+1)*10
      CALL MPI_SEND(xRADARobs(ip1:ip2,1:10),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'xRADARobs: sent from ',myproc,' to ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror
      write(nout(myproc),*) 'max xRADARobs=',maxval(xRADARobs(ip1:ip2,1:10)),' maxloc=',maxloc(xRADARobs(ip1:ip2,1:10))
      write(nout(myproc),*) 'min xRADARobs=',minval(xRADARobs(ip1:ip2,1:10)),' minloc=',minloc(xRADARobs(ip1:ip2,1:10))
      write(nout(myproc),*) 'sum xRADARobs=',sum(xRADARobs(ip1:ip2,1:10))
      endif

      tag=3100+it
      count=(ip2-ip1+1)*mxRADARdata*15
      CALL MPI_SEND(xRADARdata(ip1:ip2,1:mxRADARdata,1:15),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'xRADARdata: sent from ',myproc,' to ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror
      write(nout(myproc),*) 'max xRADARdata=',maxval(xRADARdata(ip1:ip2,1:mxRADARdata,1:15)),' maxloc=',maxloc(xRADARdata(ip1:ip2,1:mxRADARdata,1:15))
      write(nout(myproc),*) 'min xRADARdata=',minval(xRADARdata(ip1:ip2,1:mxRADARdata,1:15)),' minloc=',minloc(xRADARdata(ip1:ip2,1:mxRADARdata,1:15))
      write(nout(myproc),*) 'sum xRADARdata=',sum(xRADARdata(ip1:ip2,1:mxRADARdata,1:15))
      endif

      enddo SEND

! receive piece

      RECV : do it=1,ntrans

      if ( ttable_r(2,it) /= myproc ) cycle RECV

      tag=3000+it
      jtsk=ttable_r(1,it)-1
      ip1=ptable_r(1,2,it)
      ip2=ptable_r(2,2,it)
! sanity check
      if ( ip2 > ip2max ) ip2max=ip2
      count=ip2-ip1+1
      call MPI_RECV(nRADARdata(ip1:ip2),count,MPI_INTEGER,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'nRADARdata: received at ',myproc,' from  ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror,' ip1,ip2 ',ip1,ip2
      write(nout(myproc),*) 'max nRADARdata=',maxval(nRADARdata(ip1:ip2)),' maxloc=',maxloc(nRADARdata(ip1:ip2))
      write(nout(myproc),*) 'min nRADARdata=',minval(nRADARdata(ip1:ip2)),' minloc=',minloc(nRADARdata(ip1:ip2))
      write(nout(myproc),*) 'sum nRADARdata=',sum(nRADARdata(ip1:ip2))
      endif

      tag=3050+it
      count=(ip2-ip1+1)*10
      call MPI_RECV(xRADARobs(ip1:ip2,1:10),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'xRADARobs: received at ',myproc,' from ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror
      write(nout(myproc),*) 'max xRADARobs=',maxval(xRADARobs(ip1:ip2,1:10)),' maxloc=',maxloc(xRADARobs(ip1:ip2,1:10))
      write(nout(myproc),*) 'min xRADARobs=',minval(xRADARobs(ip1:ip2,1:10)),' minloc=',minloc(xRADARobs(ip1:ip2,1:10))
      write(nout(myproc),*) 'sum xRADARobs=',sum(xRADARobs(ip1:ip2,1:10))
      endif

      tag=3100+it
      count=(ip2-ip1+1)*mxRADARdata*15
      call MPI_RECV(xRADARdata(ip1:ip2,1:mxRADARdata,1:15),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'xRADARdata: received at ',myproc,' from ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror
      write(nout(myproc),*) 'max xRADARdata=',maxval(xRADARdata(ip1:ip2,1:mxRADARdata,1:15)),' maxloc=',maxloc(xRADARdata(ip1:ip2,1:mxRADARdata,1:15))
      write(nout(myproc),*) 'min xRADARdata=',minval(xRADARdata(ip1:ip2,1:mxRADARdata,1:15)),' minloc=',minloc(xRADARdata(ip1:ip2,1:mxRADARdata,1:15))
      write(nout(myproc),*) 'sum xRADARdata=',sum(xRADARdata(ip1:ip2,1:mxRADARdata,1:15))
      endif
 
      enddo RECV  

! sanity check, for a sending task
      if ( ip1min /= 999999  .and. ip1min /= nRADARobs+1 ) then
      print*,'myproc=',myproc,' inconsistent ip1max ',ip1min,nRADARobs+1
      CALL abort
      endif

! for a receiving task
      if ( ip2max /= -999999 .and. ip2max /= nRADARobs ) then
      print*,'myproc=',myproc,' inconsistent ip2max ',ip2max,nRADARobs
      CALL abort
      endif

      end subroutine DistributeRadarObs

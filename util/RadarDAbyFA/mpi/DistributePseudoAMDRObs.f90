      subroutine DistributePseudoAMDRObs

      use mod_kons, only : jpim
      use mod_luio, only : nout
      use mod_obs
      use mod_mpi

      implicit none

      integer :: it, tag, count, ierror, jtsk, ip1, ip2, ip1min, ip2max
      logical :: lprint=.FALSE.

      ip1min=999999
      ip2max=-999999

      SEND2 : do it=1,ntrans

      if ( myproc /= ttable_a(1,it) ) cycle SEND2

      tag=4000+it
      jtsk=ttable_a(2,it)-1
      ip1=ptable_a(1,1,it)
! sanity check
      if ( ip1 < ip1min ) ip1min=ip1
      ip2=ptable_a(2,1,it)
      count=ip2-ip1+1
      CALL MPI_SEND(nAMDRdata(ip1:ip2),count,MPI_INTEGER,jtsk,tag,MPI_COMM_WORLD,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'nAMDRdata: sent from ',myproc,' to  ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror,' ip1,ip2 ',ip1,ip2
      write(nout(myproc),*) 'max nAMDRdata=',maxval(nAMDRdata(ip1:ip2)),' maxloc=',maxloc(nAMDRdata(ip1:ip2))
      write(nout(myproc),*) 'min nAMDRdata=',minval(nAMDRdata(ip1:ip2)),' minloc=',minloc(nAMDRdata(ip1:ip2))
      write(nout(myproc),*) 'sum nAMDRdata=',sum(nAMDRdata(ip1:ip2))
      endif

      tag=4050+it
      count=(ip2-ip1+1)*7
      CALL MPI_SEND(xAMDRobs(ip1:ip2,1:7),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'xAMDRobs: sent from ',myproc,' to ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror
      write(nout(myproc),*) 'max xAMDRobs=',maxval(xAMDRobs(ip1:ip2,1:7)),' maxloc=',maxloc(xAMDRobs(ip1:ip2,1:7))
      write(nout(myproc),*) 'min xAMDRobs=',minval(xAMDRobs(ip1:ip2,1:7)),' minloc=',minloc(xAMDRobs(ip1:ip2,1:7))
      write(nout(myproc),*) 'sum xAMDRobs=',sum(xAMDRobs(ip1:ip2,1:7))
      endif

      tag=4100+it
      count=(ip2-ip1+1)*mxAMDRdata*7
      CALL MPI_SEND(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'xAMDRdata: sent from ',myproc,' to ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror
      write(nout(myproc),*) 'max xAMDRdata=',maxval(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7)),' maxloc=',maxloc(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7))
      write(nout(myproc),*) 'min xAMDRdata=',minval(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7)),' minloc=',minloc(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7))
      write(nout(myproc),*) 'sum xAMDRdata=',sum(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7))
      endif

      enddo SEND2

      RECV2 : do it=1,ntrans

      if ( myproc /= ttable_a(2,it) ) cycle RECV2

      tag=4000+it
      jtsk=ttable_a(1,it)-1
      ip1=ptable_a(1,2,it)
      ip2=ptable_a(2,2,it)
! sanity check
      if ( ip2 > ip2max ) ip2max=ip2
      count=ip2-ip1+1
      call MPI_RECV(nAMDRdata(ip1:ip2),count,MPI_INTEGER,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'nAMDRdata: received at ',myproc,' from  ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror,' ip1,ip2 ',ip1,ip2
      write(nout(myproc),*) 'max nAMDRdata=',maxval(nAMDRdata(ip1:ip2)),' maxloc=',maxloc(nAMDRdata(ip1:ip2))
      write(nout(myproc),*) 'min nAMDRdata=',minval(nAMDRdata(ip1:ip2)),' minloc=',minloc(nAMDRdata(ip1:ip2))
      write(nout(myproc),*) 'sum nAMDRdata=',sum(nAMDRdata(ip1:ip2))
      endif

      tag=4050+it
      count=(ip2-ip1+1)*7
      call MPI_RECV(xAMDRobs(ip1:ip2,1:7),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'xAMDRobs: received at ',myproc,' from ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror
      write(nout(myproc),*) 'max xAMDRobs=',maxval(xAMDRobs(ip1:ip2,1:7)),' maxloc=',maxloc(xAMDRobs(ip1:ip2,1:7))
      write(nout(myproc),*) 'min xAMDRobs=',minval(xAMDRobs(ip1:ip2,1:7)),' minloc=',minloc(xAMDRobs(ip1:ip2,1:7))
      write(nout(myproc),*) 'sum xAMDRobs=',sum(xAMDRobs(ip1:ip2,1:7))
      endif

      tag=4100+it
      count=(ip2-ip1+1)*mxAMDRdata*7
      call MPI_RECV(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7),count,MPI_REAL8,jtsk,tag,MPI_COMM_WORLD,mpistatus,ierror)

      if ( lprint ) then
      write(nout(myproc),*) &
      'xAMDRdata: received at ',myproc,' from ',jtsk+1,' count ',count,' message tag ',tag,' return code ',ierror
      write(nout(myproc),*) 'max xAMDRdata=',maxval(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7)),' maxloc=',maxloc(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7))
      write(nout(myproc),*) 'min xAMDRdata=',minval(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7)),' minloc=',minloc(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7))
      write(nout(myproc),*) 'sum xAMDRdata=',sum(xAMDRdata(ip1:ip2,1:mxAMDRdata,1:7))
      endif

      enddo RECV2

! sanity check
      if ( ip1min /= 999999  .and. ip1min /= nAMDRobs+1 ) then
      print*,'myproc=',myproc,' inconsistent ip1max ',ip1min,nAMDRobs+1
      CALL abort
      endif

      if ( ip2max /= -999999 .and. ip2max /= nAMDRobs ) then
      print*,'myproc=',myproc,' inconsistent ip2max ',ip2max,nAMDRobs
      CALL abort
      endif

      end subroutine DistributePseudoAMDRObs

      program testn
      implicit none
      integer ierror, iblen
      integer nproc, maxproc, mpe_nproc, mpe_myrank
      parameter (maxproc = 20, iblen = maxproc*100)
      integer iprcids(maxproc), ibuf(iblen)
      call mpe_init(.true.,ierror)
c      if (mpe_myrank() .eq. 1) then
         nproc = mpe_nproc()
         print *,'nproc=',nproc
c      endif
      if (nproc .gt. 0 .and. nproc .le. maxproc) 
     $     call work(iprcids, nproc, ibuf, iblen)
      call mpe_end(ierror)
      end
c     -----------------------------------------------------------------
      subroutine work(iprcids, nproc, ibuf, iblen)
      implicit none
      integer iblen
      integer ibuf(iblen)
      integer nproc
      integer iprcids(nproc)
      logical lflag
      integer ime, j
      integer ierror, itag, icount, itype, icomm
      integer isync, iblock
      integer ifo, ircount, irfrom, irtag
      integer mpe_myrank
      integer loop150

      ime=mpe_myrank()
      write(6,*) ime,': started'
      call flush(6)
      do 50 j=1,iblen
         ibuf(j)=0
 50   continue     

      do 120 j=1,nproc
         if(j.ne.ime) then
            iprcids(j)=j
         endif   
 120  continue     
      iprcids(ime) = -1

      do 100 j=1,nproc
         if(j.eq.ime) go to 100
         itag=100+ime
         icount=100*(j+1)
         itype=1   ! jpe_integer
         icomm=0
         isync=0
         iblock=0
c--         iblen=2000
         write(6,*) ime,': send ->',iprcids(j)
         call flush(6)
         call mpe_send(
     $        ibuf,icount,itype,
     $        iprcids(j),itag,icomm,isync,iblock,
     $        ierror)
 100  continue    

      loop150 = 0
 150  continue
      loop150=loop150+1
c      if (ime.eq.1 .and. mod(loop150,5).eq.0) 
c     $     print *,'loop150=',loop150
      do 200 j=1,nproc
         ifo=iprcids(j)
         if(ifo.lt.0) go to 200
         itag=100+ifo
         call mpe_probe(ifo,itag,icomm,.false.,lflag,ierror)
         if(lflag) then
            call mpe_recv(
     $           ibuf,iblen,itype,ifo,itag,icomm,isync,iblock,
     $           ircount,irfrom,irtag,ierror)
            write(6,*) ime,': recv <-',ifo,irfrom
            call flush(6)
            iprcids(j)=-1
         endif   
 200  continue    

      do 300 j=1,nproc
         if(iprcids(j).ge.0) go to 150
 300  continue     

      return
      end   
                     

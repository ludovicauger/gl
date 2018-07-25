      SUBROUTINE wrbogusradar(radarname,lun,nppis)

      use mod_kons
      use mod_mpi, only : myproc
      use mod_luio, only : nout, d2bufluo
      use mod_radar, only : lradarmask, nrows, ncols, idim, jdim, OBSDOWSCAN, OBSREFSCAN, bmetadata, simrefcal, simdowcal 
 
      use iso_c_binding, only: c_float, c_int8_t

      implicit none

      integer, intent(in) :: lun, nppis
      character(len=15), intent(in) :: radarname

      character(len=5) :: clabel='SCNXX'
      character(len=9) :: zfile='z_fort.XX', dfile='d_fort.XX', wfile='w_fort.XX'

      real(kind=c_float), dimension(ncols,nrows) :: dbzdata, vrdata, wdata
      integer(kind=c_int8_t), dimension(ncols,nrows) :: idbzdata, ivrdata, iwdata
      
      integer :: ippi, i, j, iolength
      real(kind=c_float) :: ccmax, ccmin, dbzmax, dbzmin, dowmax, dowmin
!
!!  End of dclarations 
!

      PPIS: do ippi=1,nppis

      write(clabel(4:5),'(I2.2)') ippi
      write(zfile(8:9),'(I2.2)')  lun+(ippi-1) 
      write(dfile(8:9),'(I2.2)')  lun+(ippi-1)
      write(wfile(8:9),'(I2.2)')  lun+(ippi-1)

      dbzdata=255.0E00 
      vrdata=255.0E00
      wdata=255.0E00
     
      ccmax=254.0E00
      ccmin=0.0E00
     
      if ( simrefcal(2,ippi) == missing .or. simrefcal(1,ippi) == missing ) then
      write(nout(myproc),*) 'wrbogusradar: simrefcal(2,ippi) == missing .or. simrefcal(1,ippi) == missing ? '
      call abort      
      else 
      dbzmax=10*log10(simrefcal(2,ippi)) 
      dbzmin=10*log10(simrefcal(1,ippi))
      bmetadata(30)=(dbzmax-dbzmin)/(ccmax - ccmin)
      bmetadata(29)=dbzmax - bmetadata(30) * ccmax 
      endif

      if ( simdowcal(2,ippi) == missing .or. simdowcal(1,ippi) == missing ) then
      write(nout(myproc),*) 'wrbogusradar: simdowcal(2,ippi) == missing .or. simdowcal(1,ippi) == missing ? '
      call abort
      else
      dowmax=simdowcal(2,ippi)
      dowmin=simdowcal(1,ippi)
      bmetadata(32)=(dowmax-dowmin)/(ccmax - ccmin)
      bmetadata(31)=dowmax - bmetadata(32) * ccmax
      endif

! do not wherized this!
      do i=1,idim
      do j=1,jdim
      if ( OBSREFSCAN(i,j,ippi) /= missing )  dbzdata(i,j)=(10. * log10(OBSREFSCAN(i,j,ippi)) - bmetadata(29) )/bmetadata(30)
      if ( OBSDOWSCAN(i,j,ippi) /= missing )  vrdata(i,j)=( OBSDOWSCAN(i,j,ippi) - bmetadata(31) )/bmetadata(32) 
      enddo
      enddo
    
      idbzdata=int(dbzdata,kind=c_int8_t) 
      call statistics(dbzdata(1:idim,1:jdim),idbzdata(1:idim,1:jdim),idim,jdim,'_dbzdat_')

      ivrdata=int(vrdata,kind=c_int8_t)
      call statistics(vrdata(1:idim,1:jdim),ivrdata(1:idim,1:jdim),idim,jdim,'_vrdata__')
 
! wmoblock
      write(nout(myproc),'(A18,I6)')    radarname(1:4)//clabel(1:5)//'3 01 001 ',int(bmetadata(1))
! wmostat
      write(nout(myproc),'(A18,I6)')    radarname(1:4)//clabel(1:5)//'         ',int(bmetadata(2))
! year
      write(nout(myproc),'(A18,I6)')    radarname(1:4)//clabel(1:5)//'3 01 011 ',int(bmetadata(3))
! month
      write(nout(myproc),'(A18,I6)')    radarname(1:4)//clabel(1:5)//'         ',int(bmetadata(4))
! day
      write(nout(myproc),'(A18,I6)')    radarname(1:4)//clabel(1:5)//'         ',int(bmetadata(5))
! hour
      write(nout(myproc),'(A18,I6)')    radarname(1:4)//clabel(1:5)//'3 01 013 ',int(bmetadata(6))
! min
      write(nout(myproc),'(A18,I6)')    radarname(1:4)//clabel(1:5)//'         ',int(bmetadata(7))
! sec
      write(nout(myproc),'(A18,I6)')    radarname(1:4)//clabel(1:5)//'         ',int(bmetadata(8))
! radar lat
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'3 01 022 ',bmetadata(9)
! radar lon
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'         ',bmetadata(10)
! radar sta height
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'         ',bmetadata(11)
! radar constant
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'0 02 100 ',bmetadata(12) 
! 3-dB beamwidth (degree)
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'0 02 106 ',bmetadata(13)
! Antenna Height above tower base
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'0 02 102 ',bmetadata(14) 
! freq
      write(nout(myproc),'(A18,F12.1)') radarname(1:4)//clabel(1:5)//'0 02 121 ',bmetadata(15)
! prf
      write(nout(myproc),'(A18,F6.1)')  radarname(1:4)//clabel(1:5)//'0 02 125 ',bmetadata(16)
! pulse width
      write(nout(myproc),'(A18,F10.8)') radarname(1:4)//clabel(1:5)//'0 02 138 ',bmetadata(17)
! Minimum detectable signal at 1 Km (sensibility) dBZo
      write(nout(myproc),'(A18,F10.4)') radarname(1:4)//clabel(1:5)//'0 02 137 ',bmetadata(18) 
! n pulses
      write(nout(myproc),'(A18,I6)')    radarname(1:4)//clabel(1:5)//'0 25 003 ',int(bmetadata(19))
! 2-way csk dBZ/km
      write(nout(myproc),'(A18,F10.8)') radarname(1:4)//clabel(1:5)//'0 25 031 ',bmetadata(20)
! rbinsize
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'0 21 201 ',bmetadata(21)
! az res
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'0 21 202 ',bmetadata(22)
! bin offset
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'0 21 203 ',bmetadata(23)
! az offset
      write(nout(myproc),'(A18,F10.5)') radarname(1:4)//clabel(1:5)//'0 21 204 ',bmetadata(24)
! ncols
      write(nout(myproc),'(A18,I4)')    radarname(1:4)//clabel(1:5)//'0 30 194 ',int(bmetadata(25))
! nrows
      write(nout(myproc),'(A18,I4)')    radarname(1:4)//clabel(1:5)//'0 30 195 ',int(bmetadata(26))
! el
      write(nout(myproc),'(A18,F4.1)')  radarname(1:4)//clabel(1:5)//'0 02 135 ',0.5_jprb + (nppis-ippi)*1.0_jprb
! spind
      write(nout(myproc),'(A18,I2)')    radarname(1:4)//clabel(1:5)//'0 02 193 ',int(bmetadata(28)) 
! dBZ offset
      write(nout(myproc),'(A18,F8.3)')  radarname(1:4)//clabel(1:5)//'0 21 198 ',bmetadata(29)
! dBZ incr
      write(nout(myproc),'(A18,F8.3)')  radarname(1:4)//clabel(1:5)//'0 21 199 ',bmetadata(30)
! 1-byte map
      write(nout(myproc),'(A27)')       radarname(1:4)//clabel(1:5)//'3 21 193 '//zfile(1:9)

      inquire (iolength=iolength) idbzdata
      open(d2bufluo(myproc),file=zfile(1:9),FORM='UNFORMATTED',ACCESS='DIRECT',RECL=iolength)

      write(d2bufluo(myproc),REC=1) idbzdata
      close(d2bufluo(myproc))

! DOW offset
      write(nout(myproc),'(A18,F8.3)')  radarname(1:4)//clabel(1:5)//'0 21 205 ',bmetadata(31)
! DOW incr
      write(nout(myproc),'(A18,F8.3)')  radarname(1:4)//clabel(1:5)//'0 21 206 ',bmetadata(32)
! 1-byte map
      write(nout(myproc),'(A27)')       radarname(1:4)//clabel(1:5)//'3 21 193 '//dfile(1:9)

      open(d2bufluo(myproc),file=dfile(1:9),FORM='UNFORMATTED',ACCESS='DIRECT',RECL=iolength)
      write(d2bufluo(myproc),REC=1) ivrdata
      close(d2bufluo(myproc))

! W offset
      write(nout(myproc),'(A18,F8.3)')  radarname(1:4)//clabel(1:5)//'0 21 207 ',bmetadata(33)
! W incr
      write(nout(myproc),'(A18,F8.3)')  radarname(1:4)//clabel(1:5)//'0 21 208 ',bmetadata(34)
! 1-byte map
      write(nout(myproc),'(A27)')       radarname(1:4)//clabel(1:5)//'3 21 193 '//wfile(1:9)

      open(d2bufluo(myproc),file=wfile(1:9),FORM='UNFORMATTED',ACCESS='DIRECT',RECL=iolength)
      iwdata=int(wdata,kind=c_int8_t)
      write(d2bufluo(myproc),REC=1) iwdata
      close(d2bufluo(myproc))

      enddo PPIS 

      CONTAINS

      subroutine statistics(data,idata,nx,ny,label)

      implicit none

      real(kind=c_float), dimension(nx,ny),   intent(in) :: data
      integer(kind=c_int8_t), dimension(nx,ny),   intent(in) :: idata
      integer, intent(in) :: nx, ny
      character(len=8), intent(in) :: label

      integer :: histo(0:255),ihisto(0:255)

      integer :: i, ic, rc
      real    :: frtot, ifrtot

        !
        ! Counting
        !

      write(*,'(A,I6.6,A,I6.6,A,I6.6)') 'Statistics'//label//' nx ',nx,' ny ',ny,' Ntot ',nx*ny
      write(*,'(A,F5.1)') 'Statistics'//label//' Maxval ',maxval(data)
      write(*,'(A,F5.1)') 'Statistics'//label//' Minval ',minval(data)

      lradarmask(1:nx,1:ny)=.FALSE.
      where ( data(1:nx,1:ny) == 0 ) lradarmask(1:nx,1:ny)=.TRUE.
      write(*,'(A,I6.6)') 'Statistics'//label//' # - zero ',count(lradarmask(1:nx,1:ny))

      !
      ! 255 regarded as missing indicator
      !

      lradarmask(1:nx,1:ny)=.FALSE.
      where ( data(1:nx,1:ny) == 255 ) lradarmask(1:nx,1:ny)=.TRUE.
      rc=count(lradarmask(1:nx,1:ny))

      lradarmask(1:nx,1:ny)=.FALSE.
      where ( idata(1:nx,1:ny) == 255 ) lradarmask(1:nx,1:ny)=.TRUE.
      ic=count(lradarmask(1:nx,1:ny))      


      write(*,'(A,I6.6,X,I6.6,A,F5.1)') 'Statistics'//label//' # - missing ',rc,ic,&
                                        ' %= ',100.*count(lradarmask(1:nx,1:ny))/(nx*ny)

      lradarmask(1:nx,1:ny)=.FALSE.
      where ( data(1:nx,1:ny) >= 0 .and. data(1:nx,1:ny) <= 254 ) lradarmask(1:nx,1:ny)=.TRUE.
      rc=count(lradarmask(1:nx,1:ny))

      lradarmask(1:nx,1:ny)=.FALSE.
      where ( data(1:nx,1:ny) >= 0 .and. idata(1:nx,1:ny) <= 254 ) lradarmask(1:nx,1:ny)=.TRUE.
      ic=count(lradarmask(1:nx,1:ny))

      write(*,'(A,I6.6,X,I6.6,A,F5.1)') 'Statistics'//label//' # - DATA[0-254] ',rc,ic,&
                                        ' %= ',100.*count(lradarmask(1:nx,1:ny))/(nx*ny)

        !
        ! Histograms
        !

      histo=0
      do i=0,255
      lradarmask(1:nx,1:ny)=.FALSE.
      where ( data == float(i) ) lradarmask(1:nx,1:ny)=.TRUE.
      histo(i)=count(lradarmask(1:nx,1:ny))

      lradarmask(1:nx,1:ny)=.FALSE.
      where ( idata == i ) lradarmask(1:nx,1:ny)=.TRUE.
      ihisto(i)=count(lradarmask(1:nx,1:ny))
      enddo

      frtot=0.
      do i=0,255
      write(*,'(A,I3.3,A3,I6.6,X,I6.6,A4,F5.1,X,F5.1)') &
      & 'Statistics'//label//' HistogramN: bin ',i,' N ',histo(i),ihisto(i),' fr ',100.*histo(i)/sum(histo),100.*ihisto(i)/sum(ihisto)
      frtot=frtot+100.*histo(i)/sum(histo)
      ifrtot=ifrtot+100.*ihisto(i)/sum(ihisto)
      enddo

      write(*,'(A,I6.6,X,I6.6,A,I6.6)') 'Statistics'//label//' check, sum ',sum(histo),sum(ihisto),' Ntot ',nx*ny
      write(*,'(A,F5.1,X,F5.1)') 'Statistics'//label//' check, frtot ',frtot,ifrtot

      end subroutine statistics

      END SUBROUTINE wrbogusradar

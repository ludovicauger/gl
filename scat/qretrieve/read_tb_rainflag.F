      subroutine read_tb_rainflag
c---------------------------------------------------
c     subroutine that reads the rain flag/atmospheric
c     correction as generated from the QS brightness 
c     temperatures, using the simulated transmittance
c     algorithm
c     rainflg =1 (heavy rain detected)
c     rainflg =0 (clear to light rain)
c     
c     atten is the two-way nadir attenuation in dB.
c     atten should be added to the sigma naugh
c     before to perform the wind retrieval.
c
c     This programs reads a set of files. 
c     These files should be in the same directory 
c     as this program.
c
c     Sid-Ahmed Boukabara AER 2000.
c     modified by M. Leidner 10 Feb 2000
c       - now a subroutine which returns flags and
c         attenuations in (wvc,row,orbit) arrays
c     F. Guillaume METEO FRANCE 12/11/2009
c        check for memory allocations
c---------------------------------------------------
      USE QRAIN
      character*5 orbits(norbitsmax)
      integer     norbits(norbitsmax)
      logical lexst 
      character rainfile*80
      real atten(1624,76),rainflg(1624,76)
      integer :: iretalloc

!*    Open and read orbit number file; must exist

      inquire(file='qscat_orbit_numbers.txt', exist=lexst)
      if(.not.lexst) then
        write(*,*) 'ERROR! qscat_orbit_numbers file does not ',
     &             'exist.  Stopping.'
        stop 'Error opening input file in read_tb_rainflag'
      endif

      open(80,file='qscat_orbit_numbers.txt',status='old',
     &     form='formatted')

      iorbits=0
 100  continue
      read(unit=80,fmt='(I5)',end=101) iorbit
      iorbits=iorbits+1
      if(iorbits > norbitsmax) stop 'Too many orbits.'
      norbits(iorbits)=iorbit
      write(orbits(iorbits),fmt='(I5.5)') iorbit
      goto 100
 101  continue
      close(80)

      print*,'in read_tb_rainflag, norbits=',norbits
      print*,'                      orbits=',orbits
      print*,'                     iorbits=',iorbits

      iorbit_first = minval(norbits(1:iorbits))
      iorbit_last  = maxval(norbits(1:iorbits))

      allocate(AER_Tb_rainflag(76,1624,iorbit_first:iorbit_last),
     &         AER_Tb_atten   (76,1624,iorbit_first:iorbit_last),
     &         STAT=iretalloc)
      if (iretalloc /= 0) then
        stop 'Cannot allocate memory for AER_Tb_rainflag & AER_Tb_atten'
      endif

      AER_Tb_rainflag(:,:,:) = -1
      do jorb=1,iorbits
         iorbit=norbits(jorb)
         rainfile=orbits(jorb)//'.dat'
         inquire(file=rainfile, exist=lexst)
         if(.not.lexst) then
           write(*,*) 'Tb_rainflag/attenuation file ',rainfile,
     &      ' not present for orbit ', orbits(jorb),
     &      '.  Skipping to next orbit...'
           cycle
         endif
         open(20,file=rainfile,status='old',
     &        access='direct',recl=76*1624*8)
         print *, 'Processing:',rainfile
         read(20,rec=1) rainflg
         read(20,rec=2) atten
         close(20)
         do jrow=1,1624
            do jwvc=1,76
               AER_Tb_rainflag(jwvc,jrow,iorbit)=
     &          int(rainflg(jrow,jwvc))
               AER_Tb_atten(jwvc,jrow,iorbit)=
     &          atten(jrow,jwvc) 
            enddo
         enddo
      ENDDO                     

      return
      END

      subroutine read_speed_bias(bias,lspbias)

      USE OINVERT
      USE OSCAT_WIND, ONLY : nwvc,spbin
      
      implicit none
      integer      :: nnode,jhead
      integer      :: wsbin
      integer      :: ifile
      integer,parameter:: headlines=5
      
      real         :: bin,speed,vbias
      real         :: bias(nwvc,spbin)
      character*10 :: csat
      character*6  :: node
      character*3  :: wvc
      character*2  :: aa
      character*80 :: header
      logical      :: lspbias
           
      print*, 'OPEN OSCAT SPEED BIAS FILE'

      open(567,file='oscat_speed.cor',
     &    form='formatted')    
!     WVC are 36 
!     Wind speed bins are 70, from 0.5 to 35
      do jhead=1,headlines
        read(567,'(A)') header
	write(*,*) header
      enddo     
      do nnode=1,nwvc
         read(567,'(2A)',end=20)node,wvc 
!	 write(*,*) node, wvc
         do wsbin=1,spbin
             read(567,*)bin,vbias
!	     write(*,*) bin,aa,vbias
	     bias(nnode,wsbin)=vbias
!	     write(*,*) nnode, wsbin,bias(nnode,wsbin)
         enddo
      enddo
20    print*,'END OSCAT_BIAS FILE'      
      LSPBIAS=.TRUE.
     
     
      close(567)
      end
      

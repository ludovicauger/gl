      subroutine read_speed_bias(isat,nwvc,spbin,bias,lspbias)

      USE PARERSCA, ONLY   : jpooceansat2, jphhy2a, jpriss, jposcatsat1
      
      implicit none
      integer      :: nnode,jhead,isat,nwvc
      integer      :: wsbin,spbin
      integer      :: ifile
      integer,parameter:: headlines=5
      
      real         :: bin,speed,vbias
      real         :: bias(nwvc,spbin)
      character*10 :: csat
      character*6  :: node
      character*3  :: wvc
      character*2  :: aa
      character*80 :: header,biasfile
      logical      :: lspbias
           
      if (isat == jpooceansat2 ) biasfile='oscat_speed.cor'  
      if (isat == jpriss       ) biasfile='rscat_speed.cor' 
      if (isat == jphhy2a      ) biasfile='hscat_speed.cor' 
      if (isat == jposcatsat1  ) biasfile='sscat_speed.cor' 
      
      
      print*, 'Opening SPEED BIAS FILE ',biasfile
      
      open(567,file=biasfile, form='formatted')    
      do jhead=1,headlines
         read(567,'(A)') header
!        write(0,*) 'header ',header
      enddo     
      
      do nnode=1,nwvc
         read(567,'(2A)',end=20)node,wvc 
!	 write(*,*) node, wvc
         do wsbin=1,spbin
             read(567,*)bin,vbias
	     bias(nnode,wsbin)=vbias
!	     write(*,*) 'Node,wsbin,bias ',nnode, wsbin,bias(nnode,wsbin)
         enddo
      enddo
20    print*,'END KSCAT_BIAS FILE'      
      LSPBIAS=.TRUE.
      write(*,*) 'READ - LSPBIAS SET TO TRUE ',lspbias
      close(567)
      end
      

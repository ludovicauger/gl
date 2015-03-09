      subroutine kscat_write_bufr(iub,isubtp,nwvc,xdat,wind)

      use datstat_scat
      USE KSCAT_WIND
      USE OSCAT_BUFR
      implicit none
!
!
!     PURPOSE:
!
!        Write one OCEANSAT-2 BUFR message.
!
!     MODIFICATION:
!          G. DE CHIARA *ECMWF*  19/04/2011
!  		Adaption to OSCAT L2B BUFR products
!
!
      TYPE (DSTAT) :: xdat(mxwvc,nant,nvals)
      TYPE (OWIND) :: wind(mxwvc)

      real, external :: hmod
!
!     NumberWindVectorCells, NumberBeams, Maximunambs, MaxiumumSigma0s
      integer, parameter :: ms0=4

!     NumberParameters_Identification, NumberParameters_WIND, NumberParameters_Sigma0
      integer, parameter :: npid=24
      integer, parameter :: npwind=5
      integer, parameter :: nps0=14

!     NumberParameters
      integer, parameter :: np=npid+npwind*namb+4*(1+nps0*4)

c     BUFR parameters
c     Maximum length of each BUFR section
      integer jsec0, jsec1, jsec2, jsec3, jsec4, jbufl
      parameter(jsec0=3, jsec1=40, jsec2=4096, jsec3=4, jsec4=2, jbufl=
     & 8192)
c     Maximum length of delayed replication factors
      integer kdlen
      parameter (kdlen=200)

c     BUFR variables and workspace
      integer ktdlen, kbufl, ksize
      integer kbufr(jbufl)
      integer ksec0(jsec0), ksec1(jsec1),
     $        ksec2(jsec2), ksec3(jsec3), ksec4(jsec4)
      integer kdata(kdlen)
      integer ktdlst(500)  ! can hold up to 500 data descriptors
      real :: values(np,nwvc)
      real, parameter :: rmiss = 1.7E38
      character*80 cvals(np)

c     Unit numbers for output file
      integer iub
      integer return_code,iwvc,ip,nsub
      logical :: lok
      integer :: iant,ival,iyear,imonth,iday,ihour,isubtp,nwvc
      integer :: imin,ioff,ipol,nsig,iwind,ckwind
      integer :: countsp,countdir,minsolv
      real    :: xwvc
      real    :: sp_val, dr_val,sp,dr

!     3.1 Initialize values array

      nsub=0
      
      do iwvc=1,nwvc
c        Only write out when there are a sufficient number of ambiguities
         if(wind(iwvc)%nsol<nsolmin) then
c	   write(0,*) 'not enough number of ambiguities'	 
	   cycle
	 endif  
	 
c        Consistency check between the number of solutions and valid wind solutions
         countsp=0 
	 countdir=0
	 minsolv=min(wind(iwvc)%nsol,namb)
         do ckwind=1,minsolv
	    sp_val=wind(iwvc)%wspeed(ckwind)
	    dr_val=wind(iwvc)%wdirec(ckwind)
	    if (sp_val.ge.0 .and. sp_val .le. 99) countsp=countsp+1
	    if (( dr_val.ge.0) .and. dr_val.le.360) countdir=countdir+1	      
	 enddo
	 if (countsp.ne.countdir .or. countsp.ne.minsolv) then 
c	    write(0,*) 'wrong number of ws and wd'
	    cycle
	 endif   
	    	 
c        Some QC on WVC
         xwvc=xdat(iwvc,1,jcross)%xm
	 
	 	 
         if (nint(xwvc)<1 .or. nint(xwvc)>nwvc ) then
c	     write(0,*) 'wrong xwvc ',xwvc
             cycle
         endif
         nsub=nsub+1
   
c        Initialize
         do ip=1,np
            values(ip,nsub)=rmiss
         end do

c        Fill common part (stored at iant=1)
         iant=1
         values( 1,nsub)=xdat(iwvc,iant,jsatid)%xm
	 !values( 1,nsub)=421   !!!! temporary code
	 values( 2,nsub)=xdat(iwvc,iant,jdisat)%xm
c        values( 3,nsub)=xdat(iwvc,iant,jinstr)%xm  ! current value outside BUFR range
         values( 4,nsub)=xdat(iwvc,iant,jgmf  )%xm
         values( 5,nsub)=xdat(iwvc,iant,jswver)%xm
	 values( 6,nsub)=xdat(iwvc,iant,jares )%xm
         values( 7,nsub)=xdat(iwvc,iant,jcres )%xm
         values( 8,nsub)=xdat(iwvc,iant,jorbit)%xm
         values( 9,nsub)=xdat(iwvc,iant,jyear )%xm
         values(10,nsub)=xdat(iwvc,iant,jmonth)%xm
         values(11,nsub)=xdat(iwvc,iant,jday  )%xm
         values(12,nsub)=xdat(iwvc,iant,jhour )%xm
         values(13,nsub)=xdat(iwvc,iant,jmin  )%xm
         values(14,nsub)=xdat(iwvc,iant,jsec  )%xm
         values(15,nsub)=xdat(iwvc,iant,jlat  )%xm
         values(16,nsub)=hmod(xdat(iwvc,iant,jlon)%xm,360.,0.5)
         values(17,nsub)=xdat(iwvc,iant,jalong)%xm
         values(18,nsub)=xwvc 
 
         

c        values(24,nsub)=xdat(iwvc,iant,jlat  )%nd
         iyear=nint(xdat(iwvc,iant,jyear)%xm)
	 imonth=nint(xdat(iwvc,iant,jmonth)%xm)
	 iday=nint(xdat(iwvc,iant,jday)%xm)
	 ihour=nint(xdat(iwvc,iant,jhour)%xm)
	 imin=nint(xdat(iwvc,iant,jmin)%xm)
	 
	 
c        Fill inverted wind part
         values(19,nsub)=wind(iwvc)%iwvc_qcflag
         values(22,nsub)=wind(iwvc)%nsol
         values(23,nsub)=wind(iwvc)%isel
         do iwind=1,min(wind(iwvc)%nsol,namb)
            ioff=npid + (iwind-1)*npwind 
            values(ioff+ 1,nsub)=wind(iwvc)%wspeed(iwind)
            values(ioff+ 2,nsub)=wind(iwvc)%dspeed(iwind)
            values(ioff+ 3,nsub)=wind(iwvc)%wdirec(iwind)
            values(ioff+ 4,nsub)=wind(iwvc)%ddirec(iwind)
            values(ioff+ 5,nsub)=wind(iwvc)%xmle  (iwind)
         enddo

        
	 
 
c        Fill sigma0 part
         do iant=1,nant
            ioff=npid + namb*npwind + (iant-1)*(1 + nps0*ms0)
            nsig=xdat(iwvc,iant,jsig)%nd
            if(nsig<=0) then 
c	       write(0,*) 'nsig < 0 '
	       cycle
            endif 
	    
            ipol=0
            if(iant==2) ipol=1
            if(iant==4) ipol=1
c           values(ioff+ 1,nsub)=nsig

c           values(ioff+ 2,nsub)=xdat(iwvc,   1,jlat)%xm
c           values(ioff+ 3,nsub)=hmod(xdat(iwvc,1,jlon)%xm,360.,0.5)
            values(ioff+ 2,nsub)=xdat(iwvc,iant,jalat)%xm
            values(ioff+ 3,nsub)=hmod(xdat(iwvc,iant,jalon)%xm,360.,0.5)
           
	    values(ioff+ 5,nsub)=xdat(iwvc,iant,jazi)%xm
            values(ioff+ 6,nsub)=xdat(iwvc,iant,jinc)%xm
            values(ioff+ 7,nsub)=ipol
            values(ioff+ 8,nsub)=xdat(iwvc,iant,jsig)%xm
            values(ioff+ 9,nsub)=xdat(iwvc,iant,jkpa)%xm
c           values(ioff+10,nsub)=xdat(iwvc,iant,jkpb)%xm ! not used at the moment
c           values(ioff+11,nsub)=xdat(iwvc,iant,jkpc)%xm ! not used at the moment
         enddo
       
      end do
       
      if (nsub==0) return   ! Complete row is missing

c**   2. Set BUFR message data descriptor list
c        -------------------------------------

      ktdlst(1) = 312211
      ktdlen = 1

c*    3.5 Create BUFR sections 0-3
c         ------------------------

c     set section 0
      ksec0(1)=0
      ksec0(2)=0
      ksec0(3)=3                ! BUFR edition number

c     set section 1
      ksec1( 1)=18
      ksec1( 2)=3
      ksec1( 3)=98              ! Originating centre (98 = ECMWF)
      ksec1( 4)=0               ! Originating sub-centre (none)
      ksec1( 5)=0               ! Update sequence number (none)
      ksec1( 6)=12              ! Bufr message type (12 = Surface data (satellite))
      ksec1( 7)=isubtp          ! Bufr message subtype (135 = local ECMWF value for Oceansat-2 data)
      ksec1( 8)=1               ! Version number of local table
      ksec1( 9)=mod(iyear,100)! |date/time of this WVC row
      ksec1(10)=imonth
      ksec1(11)=iday              !!!!mod(iyear-1,100)! |date/time of this WVC row
      ksec1(12)=ihour
      ksec1(13)=imin
      ksec1(14)=0
      ksec1(15)=6               ! Version number of master table
      ksec1(16)=0
      ksec1(17)=0
      ksec1(18)=0

c     set section 3
      ksec3(3)=nsub             ! number of subsets in this message
      ksec3(4)=192              ! data compression (192 = on, 128 = off)

c*    3.7 Encode bufr message
c         -------------------

      return_code=0
      
      call bufren( ksec0,ksec1,ksec2,ksec3,ksec4,
     1             ktdlen,ktdlst,kdlen,kdata,np,
     2             np*nsub,values,cvals,kbufl,kbufr,return_code)

      if(return_code.gt.0) then
         write(*,*) 'return_code=', return_code
         stop 'Call to bufren failed.'
      endif


c*    3.8 Write bufr message to output file
c         ---------------------------------
     
      
      ksize=kbufl*4     
      
      call pbwrite(iub,kbufr,ksize,return_code)
      if(return_code.lt.0) then
         write(*,*) 'return_code=', return_code
         stop 'Call to pbwrite failed.'
      endif

      end

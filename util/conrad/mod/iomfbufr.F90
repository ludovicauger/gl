!! $Id$

!! Copyright (C) 2010-2012, met.no.
!! 
!! This file is part of CONRAD.
!!
!! CONRAD is free software: you can redistribute it and/or modify
!! it under the terms of the GNU General Public License as published by
!! the Free Software Foundation, either version 2 of the License, or
!! (at your option) any later version.
!!
!! CONRAD is distributed in the hope that it will be useful,
!! but WITHOUT ANY WARRANTY; without even the implied warranty of
!! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!! GNU General Public License for more details.
!!
!! You should have received a copy of the GNU General Public License
!! along with CONRAD.  If not, see <http://www.gnu.org/licenses/>.

!>
!! @file iomfbufr.F90
!! @author Martin S. Gronsleth <martinsg@met.no>
!! @date Wed Sep 29 12:22:34 2010
!! 
!! @brief IO routines for Meteo-France BUFR format, only meant for
!! internal use by the conrad library.
!<

!> @brief IO routines for Meteo-France BUFR format, only meant for
!! internal use by the conrad library.
!!
!! @verbatim
!! Changelog:
!! 2010-10-14 Fix of filename (thanks Carlos Geijo Guerrero) (MartinG)
!! 2011-04-08 Several changes, allowing for more versatile and
!!            compact BUFR output (MartinG)
!! 2012-02-06 Removed "originatingSubCenter", as it is not supported
!!            in BUFR v2, thanks Eoin Whelan (MartinG)
!! @endverbatim
!! 
!! 
!! @todo General about the BUFR format:
!! Is the format used the correct way? From the very beginning I was
!! surprised by the fact that the entire header is repeated for every
!! subset. For the default 512x512 layout, this means that the header is
!! repeated for every stripe in the picture, ie. 512 times.
!! There is, however, two slots for extended delayed descriptor
!! replication factors, at position 216 and 217 (031002):
!! @verbatim
!!   1  EXTENDED DELAYED DESCRIPTOR  REPLICATION FACTOR [NUMERIC]
!! 512  EXTENDED DELAYED DESCRIPTOR  REPLICATION FACTOR [NUMERIC]
!! @endverbatim
!! Could this be used to code the entire picture in one subset?
!!
!<

module iomfbufr
  use parkind
  use conrad_constants,only:&
       &NULL,CRITICAL,ERROR,WARN,INFO,INFO2,&
       &DEBUG,DEBUG2,LOOP1,LOOP2 
  use conrad_vars,only:COUT,CERR
  implicit none
  save

  !-----------------------------------------------------------------
  !  Variable declarations 
  !-----------------------------------------------------------------

  !  These external calls are to the ECMWF F77 BUFR library (to be
  !  statically linked upon compilation):
  external::PBWRITE,BUXDES,BUPRQ,BUFREN

  !integer::nsubsets  !< Number of subsets
  integer::nrpack    !< packed observations/subsets

  !      
  !       BUFR variables and workspace
  !      
  integer,parameter::KELEM = 4000    !< Max nbr. of expanded elem (>2266)
  !integer,parameter::KVALS = 4096000 !< Expected (max) number of data values
  !                                  !< aka JWORK

  !  Section lengths specific for the Meteo-France BUFR format:
  integer,parameter::jsec0=3,jsec1=40,jsec2=4096,jsec3=4,jsec4=2 
  integer,parameter::jsup=9 

  integer::ksup(jsup),ksec0(jsec0), ksec1(jsec1),&
       & ksec2(jsec2), ksec3(jsec3), ksec4(jsec4) 
  integer,parameter::jbufl=2000000 !< max length of BUFR
  integer,parameter::JBYTE=440000
  integer,parameter::MxDes=500  !< max no. of descriptors

  ! Some hardcoded bits for Meteo-France BUFR format
  integer, parameter::mFlocalTableVer = 12   !< Local table version
  integer, parameter::encKTDLEN       = 75   !< Nbr. of  descriptors

  !> Data descriptors for the Meteo-France BUFR format
  integer, parameter::encKTDLST(encKTDLEN)=(/&
       & 321011, 301011, 301013, 301001, 301021, 2205,&
       &   2193, 25193, 321010, 2207, 25004, 2121,    &
       &   2122, 2123, 2124, 2125, 2126, 2127,        &
       &   2128, 201131, 2129, 201000, 2130, 2131,    &
       & 321006, 321007, 2136, 2198, 2199, 2200,      &
       &   2206, 321196, 5033, 6033, 30021, 30022,    &
       &   5192, 6192, 4025, 4026, 321008, 49239,     &
       &  49192, 49193, 49194, 49195, 49196, 49197,   &
       &  49198, 49199, 49200, 49208, 49224, 101000,  &
       &  31001, 21219, 321205, 321207, 7021, 4005,   &
       &   4006, 101000, 31001, 48192, 105000, 31002, &
       & 103000, 31002, 30002, 49227, 49228, 102000,  &
       &  31002, 49206, 49243 /) 

  integer::KREQ(2),KRQL         !< for BUSRQ, BUPRQ
  integer::KRQ(KELEM)           !< for BUSRQ
  integer::KPMISS, KPRUS, KOKEY !< for BUSRQ, BUPRQ

  real(KIND=JPRB)  ::RQV(KELEM)

  character(len=80)::CVALS(KELEM)
  character(len=64)::CNAMES(KELEM)
  character(len=24)::CUNITS(KELEM)

  integer::kerr,kret            !< BUFR return values
  integer::KUNITW,KUNITR        !< bufr unit (write, read) 

  character(LEN=20),parameter,private ::modname='IOMFBUFR' !< name
  integer,public::iomfbufrverbosity = INFO !< verbose output (set outside)
  logical,public::iomfbufrdebugmode = .false. !< debug mode (set outside)
  !-----------------------------------------------------------------
  !  Types corresponding to bator_decodbufr_mod.F90 Harmonie 35h1.2
  !-----------------------------------------------------------------
  !src/xrd/module/parkind1.F90 <- see 'use' above
  integer(KIND=JPIM)                :: iword

  ! src/odb/pandor/module/bufr_module.F90
  integer(KIND=JPIM), parameter :: jbpw = 32
  real(KIND=JPRB)   , parameter :: rvind=1.7E38_JPRB
  integer(KIND=JPIM), parameter :: nvind=2147483647

  ! ***
  ! Meteo-France internal format ranges
  ! ***

  !> Minimum pixel value that correspond to minimum observable value
  integer,public,parameter::MF_OBS_N_MIN  =   0
  !> Maximum pixel value that correspond to maximum observable value
  integer,public,parameter::MF_OBS_N_MAX  = 254
  !> Minimum pixel value allowed to be coded
  integer,public,parameter::MF_DATA_N_MIN =   0
  !> Maximum pixel value allowed to be coded
  integer,public,parameter::MF_DATA_N_MAX = 255

contains 

  subroutine iomfbufrOpenWrite(filename,status)
    character(len=255),intent(in)::filename
    integer,intent(out)::status

    character(len=10),parameter::subname = "BUFROpenW"
    integer::iret

    if (iomfbufrverbosity>=INFO) write(COUT,*) modname,subname,&
         &"Opening ", trim(filename),"..."

    call pbopen(kunitw, trim(filename), 'W', iret)
    if(iret.eq.-1) write(CERR,*) modname,subname,&
         & 'OPEN FAILED ON OUTPUT BUFR FILE'
    if(iret.eq.-2) write(CERR,*) modname,subname,&
         & 'INVALID FILE NAME'
    if(iret.eq.-3) write(CERR,*) modname,subname,&
         & 'INVALID OPEN MODE SPECIFIED'
    status = iret
    return
  end subroutine iomfbufrOpenWrite

  subroutine iomfbufrCloseWrite(status)
    integer,optional,intent(out)::status
    character(len=10),parameter::subname = "BUFRCloseW"
    integer::iret

    if (iomfbufrverbosity>=INFO) write(COUT,*) modname,subname,&
         &"Closing"

    call pbclose(kunitw,iret)
    if (iret /= 0) then
       if (iomfbufrverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &'Unable to close'
    endif
    if(present(status)) status = iret
    return
  end subroutine iomfbufrCloseWrite

  subroutine iomfbufrOpenRead(filename,status)
    character(len=255),intent(in)::filename
    integer,optional,intent(out)::status
    character(len=10),parameter::subname = "BUFROpenR"
    integer::iret

    if (iomfbufrverbosity>=INFO) write(COUT,*) modname,subname,&
         &"Opening ", trim(filename),"..."

    call pbopen(kunitr, trim(filename), 'R', iret)
    if (iret /= 0) then
       if (iomfbufrverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            'Unable to open ',trim(filename)
    endif
    if(present(status)) status = iret
    return
  end subroutine iomfbufrOpenRead

  subroutine iomfbufrCloseRead(status)
    integer,optional,intent(out)::status
    character(len=12),parameter::subname = "BUFRCloseR"
    integer::iret

    if (iomfbufrverbosity>=INFO) write(COUT,*) modname,subname,&
         &"Closing"

    call pbclose(kunitr,iret)
    if (iret /= 0) then
       if (iomfbufrverbosity>=CRITICAL)write(CERR,*) modname,subname,&
            &'Unable to close'
    endif
    if(present(status)) status = iret
    return
  end subroutine iomfbufrCloseRead

  !> 
  !! Will write values array to BUFR file. Assumes an already opened
  !! bufr file (pbopen), associated with the unit KUNITW 
  !! No error checking is done (@todo do it)
  !< 
  subroutine values2bufr(values,kel,originatingCenter,&
       &subsets,veclength,nAdvectionVectors,&
       &bfrstatus,alphahack)
    real(KIND=JPRB),intent(in)::values(:) !< BUFR message array
    integer,intent(in)::KEL     !< values in each subset (stride in
    !! values array)
    integer,intent(in),optional::originatingCenter !<orig. center
    !!integer,intent(in),optional::originatingSubCenter !<orig.subcenter
    integer,intent(in),optional::subsets !< Number of subsets
    integer,intent(in),optional::veclength !< (Max) vector length
    integer,intent(in),optional::nAdvectionVectors !< (Max) num of adv vecs
    integer,intent(out),optional::bfrstatus           !< return code

    !> Dirty hack to be able to code radial wind alpha (gain) value
    !> with higher precision. Decided on Radar working week, Oslo Nov
    !> 2011. Optional.
    real(kind=JPRB),intent(in),optional::alphahack    

    character(len=14)::subname = "values2bufr"
    real(KIND=JPRB)::val(size(values)) !<work array
    !                            should probably be smaller
    integer::KVALS
    integer::KEL1,NPACK,KKK,KK,ILENGTH,NCOM
    !!integer::ICH,IPOS
    integer::I,J,IO,IN
    integer::ii        !< loop counters
    integer::iskip     !< used in calls to SBYTES
    integer::ialpha    !< value of alphahack scaled t by 10^k
    integer::k         !< value of alphahack scaled t by 10^k
    integer::KPRINT=0  !< print or not in BUXDES

    integer::IYEAR
    integer::IMONTH 
    integer::IDAY   
    integer::IHOUR  
    integer::IMIN   
    integer::ISEC   

    integer::NBYTPW

    integer::lsec0(jsec0), lsec1(jsec1), lsec2(jsec2),&
         & lsec3(jsec3), lsec4(jsec4)
    character(len=80)::encCVALS(KELEM)
    character(len=64)::encCNAMES(KELEM)
    character(len=24)::encCUNITS(KELEM)


    integer::encKTDEXL = NABSI   !< Initialized to NABSI
    integer::encKEL    = NABSI   !< Initialized to NABSI
    integer::encKTDEXP(4000)     !< can hold > 2266

    integer::encKBUFR(jbufl)       
    integer::encKBUFL

    integer::isubsets                !< number of subsets
    integer::iveclength              !< (max) vector length
    integer::nAdvVecs                !< number of advection vectors
    integer::iret                    !< return code
    !> Len. del.repl.factors in each subsets
    integer,parameter::encKDLENss = 6 
    integer::encKDLEN                !< Max.len. del.repl.factors

    !> delayed replication factors in the order they appear in the
    !expanded list (currently, there are 6 in each subset)
    integer,allocatable::encKDATA(:) 

    isubsets=512                ! Number of subsets
    if (present(subsets)) then 
       isubsets=subsets         ! Number of subsets
    endif

    iveclength=512              ! (max) vector length
    if (present(veclength)) then 
       iveclength=veclength
    endif


    if (.not.allocated(encKDATA)) then
       allocate(encKDATA(encKDLENss*isubsets),stat=iret)
       if(iret /= 0) then
          write(CERR,*) modname,subname, "Allocation error (encKDATA): ",iret
          if(present(bfrstatus))then
             bfrstatus=iret
             return
          else
             stop 34
          endif
       endif
       if (iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname, "allocated&
            & encKDATA:", encKDLENss*isubsets
    else
       if (size(encKDATA) < encKDLENss*isubsets) then
          write(CERR,*) modname,subname, "ERROR: encKDATA too small: ",&
               & size(encKDATA)
          write(CERR,*) modname,subname, "  needed: ", encKDLENss*isubsets
          if(present(bfrstatus))then
             bfrstatus=35
             return
          else
             stop 35
          endif
       endif
    endif

    ! Set initial values
    KK=0
    KKK=0

    IYEAR  = NVIND
    IMONTH = NVIND
    IDAY   = NVIND
    IHOUR  = NVIND
    IMIN   = NVIND
    ISEC   = NVIND

    NBYTPW=JBPW/8

    nAdvVecs = 256
    if(present(nAdvectionVectors)) nAdvVecs=nAdvectionVectors

    !VALUE(:)=NABSO
    !VALUE(:)=RABSI
    VAL(:)=0. ! @warning @todo Set correct missing value indctr

    ! ***
    ! Create BUFR sections 0-3
    ! ***
    lsec0( 1) =   8            ! Length of section 0 in bytes
    lsec0( 2) =   0            ! Total length of BUFR message in bytes
    lsec0( 3) =   2            ! BUFR Edition number

    if(present(alphahack)) then
      lsec1( 1) =  16 + 8 ! Length of section 1 in bytes                
    else
      lsec1( 1) =  16 + 5 ! Length of section 1 in bytes                
    endif 
    lsec1( 2) =   2     ! Bufr Edition number 

    !! @warning @todo Originitating center defaults to 85
    !! which is Meteo-France. It is WRONG to do it like this, but if
    !! it is set to the actual originating/generating center, one
    !! should also provide a copy/symlink of the B and D BUFR text
    !! files. Otherwise, the BUFR decoding library will not find the
    !! correct tables. @todo Supply more optional parameters for
    !! stuff like this... (MartinG)
    lsec1( 3) =  85   ! Originating centre
    if (present(originatingCenter)) then 
       lsec1( 3) = originatingCenter
    endif
    lsec1( 4) =   1   ! Update sequence number                       
    lsec1( 5) =   0   ! Flag (presence of Section 2 in the message)  
    lsec1( 6) =   6   ! Bufr message type ( Bufr Table A)            
    lsec1( 7) =   0   ! Bufr message subtype (local use)             
    lsec1( 8) = mFlocalTableVer ! Version number of local table used

    ! These are updated later:
    lsec1( 9) =   0   ! Year ! Fixed for BUFRv2 below
    lsec1(10) =   0   ! Month                                        
    lsec1(11) =   0   ! Day                                          
    lsec1(12) =   0   ! Hour                                         
    lsec1(13) =   0   ! Minute                                       

    lsec1(14) =   0   ! Bufr Master Table used                       
    lsec1(15) =  11   ! Version number of Master table used          
!   For BUFR edition >=3 ...
!    lsec1(16) =   0   ! Originating sub-centre                       
!    if (present(originatingSubCenter)) then 
!       lsec1(16) = originatingSubCenter
!    endif
!   For BUFR edition ==4 ...
!    lsec1(16) =   0   ! Originating sub-centre                       
!    if (present(originatingSubCenter)) then 
!       lsec1(16) = originatingSubCenter
!    endif
!    lsec1(17) =   0   ! International sub-category                   
!    lsec1(18) =   0   ! Second 

    lsec1(16) = 0

    ! Nasty hack to be able to use BATOR without hardcoded 512x512
    ! layout. section element. This code assumes BUFR v2:
    ! See also length set in lsec1(1)
    
    ! To code with more than 8 bit precision, we code each value in
    ! to byte by byte

    !! iveclength (nbins) - 16 bits
    !! isubsets (nrays)   - 16 bits
    !! ialpha (Vr alpha)  - 16 bits
    !! k (Vr alpha power) -  8 bits

    ! Code veclength = nx = x_size = nvecelem = nbins in
    ! element 16-17 (16 bytes):
    iskip=0
    call sbytes(lsec1(16),iveclength,iskip,16,0,1)
    iskip=iskip+16
    ! Code ny = y_size = nsubsets = nrays in
    ! element 18-19 (16 bytes):
    call sbytes(lsec1(16),isubsets,iskip,16,0,1)
    iskip=iskip+16
    ! We have alpha=values(valstride+ioffset2+5)
    if(present(alphahack)) then
    ! Code radial wind alpha value with better precision
       k=5
       ialpha=int(alphahack*10**k)
       call sbytes(lsec1(16),ialpha,iskip,16,0,1)
       iskip=iskip+16
       call sbytes(lsec1(16),k,iskip,8,0,1)
       iskip=iskip+8
    endif

    ! Section 2 is not used, see also flag in lsec1(5)
    lsec2( 1) =  16             ! Length of section 2 in bytes
    lsec2( 2) =   0
    lsec2( 3) =   0
    lsec2( 4) =   0
    lsec2( 5) =   0
    lsec2( 6) =   0
    lsec2( 7) =   0
    lsec2( 8) =   0
    lsec2( 9) =   0
    lsec2(10) =   0
    lsec2(11) =   0
    lsec2(12) =   0
    lsec2(13) =   0
    lsec2(14) =   0
    lsec2(15) =   0
    lsec2(16) =   0

    lsec3( 1) =   0             ! Length of Section 3 in bytes 
    lsec3( 2) =   0             ! Reserved                     
    lsec3( 3) = isubsets        ! Number of subsets            
    lsec3( 4) = 128             ! Compression (192 = on, 128 = off)

    lsec4( 1) =   0             ! Length of Section 4 in bytes 
    lsec4( 2) =   0             ! Reserved

    ! Set encKEL:
    KVALS = size(values)
    if (iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,& !
         & "KVALS:",KVALS
    !!    encKEL=KVALS/isubsets
    !!    if (encKEL > KELEM) encKEL=KELEM
    encKEL=KEL

    if (iomfbufrverbosity>=DEBUG) then
       write(COUT,*) modname,subname,"encKEL:",encKEL
       write(COUT,*) modname,subname,"veclength:",veclength
       write(COUT,*) modname,subname,"subsets:",subsets
       write(COUT,*) modname,subname,"kvals:",kvals
       write(COUT,*) modname,subname,"size(values):",size(values)
       write(COUT,*) modname,subname,"size(val):",size(val)
       write(COUT,*) modname,subname,"size(enckdata):",size(enckdata)
    endif

    !Fill encKDATA: delayed replication factors
    encKDATA(:)=0

    ! @todo values of encKDATA are hardcoded here, since they need
    !  to be set in order to call BUXDES but they are still updated
    !  below... Messy.
    encKDATA(1)=           12 ! 
    encKDATA(2)=           80 ! 
    encKDATA(3)=            2 ! 
    encKDATA(4)=            1 ! 
    !!encKDATA(5)=     isubsets ! Nbr. of dBZ, flag and Vr.
    encKDATA(5)=   iveclength ! Nbr. of dBZ, flag and Vr.
    encKDATA(6)=     nAdvVecs ! Nbr. of advection vectors
    encKDLEN   =   encKDLENss

    if (iomfbufrverbosity>=DEBUG) KPRINT = 1 ! K variable is explained below

    ! Get the expanded  list

    !! BUXDES(K,KSEC1,KTDLEN,KTDLST,KDLEN,KDATA,KELEM,&
    !!    &KTDEXL,KTDEXP,CNAMES,CUNITS,KERR)
    !! K - An INTEGER variable containing 0 - no print 1 - print
    !! KSEC1 - An INTEGER array of at least 40 words containing Bufr
    !! Section 1 information. When Section 1 contains data for local
    !! use, KSEC1 should be sized accordingly. The following words of
    !! KSEC1 must be filled:
    !!   KSEC1(2) - Bufr Edition number (currently 4) KSEC1(3) -
    !!   Originating centre KSEC1(8) - Version number of local tables
    !!   used KSEC1(15)- Version number of Master table used
    !! KTDLEN - An INTEGER containing number of data descriptors
    !! KTDLST - An INTEGER array containing data descriptors for Bufr Section 3
    !! KDLEN - An INTEGER containing dimension of array KDATA
    !! KDATA - An INTEGER array containing delayed replication
    !!  factors in the order they appear in the expanded list
    !! KELEM - An INTEGER containing expected number of expanded elements
    if (iomfbufrverbosity>=DEBUG) then
       write(COUT,*) modname,subname, "pre BUXDES..."
       write(COUT,*) modname,subname, 'encKTDLEN:',encKTDLEN
       write(COUT,*) modname,subname, 'encKTDEXL:',encKTDEXL
       write(COUT,*) modname,subname, 'encKTDLST:'
       write(COUT,*) encKTDLST(:encKTDLEN)
       write(COUT,*) modname,subname, 'encKDLEN:',encKDLEN
       write(COUT,*) modname,subname, 'encKDATA(:6):',encKDATA(:6)
       write(COUT,*) modname,subname, 'LSEC1(:18):',LSEC1(:18)
    endif

    if (iomfbufrverbosity>=INFO2) write(COUT,*) modname,subname,&
         & "Calling BUXDES..."
    call BUXDES(KPRINT,LSEC1,encKTDLEN,encKTDLST,encKDLEN,encKDATA&
         &,KELEM,&
         &encKTDEXL,encKTDEXP,encCNAMES,encCUNITS,KERR)! <- output

    if(KERR /= 0) then
       write(CERR,*) modname,subname, "BUXDES failed, error code ",kerr
       if(present(bfrstatus))then
          bfrstatus=KERR
          return
       else
          stop 17
       endif
    endif
    if (iomfbufrverbosity>=DEBUG) then
       write(COUT,*) modname,subname, "post BUXDES..."
       write(COUT,*) modname,subname, 'encKTDLEN:',encKTDLEN
       write(COUT,*) modname,subname, 'encKTDEXL:',encKTDEXL
       write(COUT,*) modname,subname, 'encKTDLST:'
       write(COUT,*) encKTDLST(:encKTDLEN)
    endif

    if (iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         & "do loop: lsec3(3):",lsec3(3)
    NPACK=0
    do J=1,LSEC3(3) ! Run through all subsets (lsec3(3)=#subsets)
       NPACK=NPACK+1

       NCOM=LSEC3(3) ! Pack all subsets
       !!KEL1=KVALS/NCOM
       KEL1=KEL
       if(KEL1.gt.KELEM) KEL1=KELEM

       if(iomfbufrverbosity>=LOOP1) &
            &write(COUT,'(1X,A,A,"j(subset nbr.),kel1,&
            &kelem,kvals,encKTDEXL "&
            &,I3,I10,I10,I10,I10)') modname,subname,j,kel1,kelem&
            &,kvals,encKTDEXL

       do I=1,encKTDEXL ! fr-radar: KTDEXL around 2266 (2250)
          IO=I+(NPACK-1)*KEL1
          IN=I+(J-1)*encKEL

          !dbg
          if(IO>size(VAL)) then
             write(CERR,*) modname,subname,"IO>size(VAL):",IO,size(VAL)
             write(CERR,*) modname,subname,"max(IO) =", encKTDEXL+(NPACK-1)*KEL1
             write(CERR,*) modname,subname,"Aborting."
             if(present(bfrstatus))then
                bfrstatus=35
                return
             else
                stop 35
             endif
          endif
          if(IN>size(VALUES)) then
             write(CERR,*) modname,subname,"IN>size(VALUES):",in,size(VALUES)
             write(CERR,*) modname,subname,"max(IO) =", encKTDEXL+(J-1)*encKEL
             write(CERR,*) modname,subname,"Aborting."
             if(present(bfrstatus))then
                bfrstatus=36
                return
             else
                stop 36
             endif
          endif

          !write(COUT,*) MODNAME,SUBNAME, j,i,'  KEL,IN:',KEL,IN
          if(encCUNITS(I).eq.'CCITTIA5') then !Not the case for MFBUFR
             if(iomfbufrverbosity>=CRITICAL) write(CERR,*) modname,subname,&
                  & "Handling of CCITTIA5 not implemented"
             if(present(bfrstatus))then
                bfrstatus=37
                return
             else
                stop 37
             endif
             !IPOS=values(IN)/1000.
             !ICH=nint(values(IN)-IPOS*1000)
             !KKK=KKK+1
             !VAL(IO)=KKK*1000+ICH
             !!CVAL(KKK)=CVALS(IPOS)!make sure CVALS is set
          else
             VAL(IO)=values(IN)
             if(iomfbufrverbosity>=LOOP2) &
                  &write(COUT,'(1X,A,A,1X,I4,1X,"VAL(",I8,")=&
                  &values(",I8,")=",ES20.5)')&
                  & modname,subname,I,IO,IN,VAL(IO)
          endif
          ! Delayed replication factors:
          if(encKTDEXP(I).eq.31001.or.encKTDEXP(I).eq.31002) then
             KK=KK+1
             if(iomfbufrverbosity>=DEBUG2) write(COUT,*) modname,subname,&
                  &"encKDATA(",KK,"):",encKDATA(kk),"->",nint(VAL(IO))
             encKDATA(KK)=nint(VAL(IO))
             if(iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname,&
                  & "encKDATA(",KK,")=nint(VAL(",IO,"))=",&
                  &nint(val(IO))
          endif

          ! Descriptor 301011 contains (004001,
          ! 004002,004003) and 004001 is "YEAR".
          !!if(I <= encKDLENss)then
          select case (encKTDEXP(I))
          case (004001)
             IYEAR=nint(VAL(IO))
             if (iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,"debug ","IO&
                  &,I,IYEAR",IO,I,IYEAR
             if (iomfbufrverbosity>=LOOP1) write(COUT,*) "debug ", modname,subname, "IO,I",IO,I
             if (iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "YEAR:",nint(VAL(IO))
          case (004002) 
             IMONTH=nint(VAL(IO))
             if (iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "IMONTH:",nint(VAL(IO))
          case (004003) 
             IDAY=nint(VAL(IO))
             if (iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "IDAY:",nint(VAL(IO))
          case (004004) 
             IHOUR=nint(VAL(IO))
             if (iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "IHOUR:",nint(VAL(IO))
          case (004005) 
             IMIN=nint(VAL(IO))
             if (iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "IMIN:",nint(VAL(IO))
          case (004006) 
             ISEC=nint(VAL(IO))
             if (iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "ISEC:",nint(VAL(IO))
          end select
       enddo!I=1,KTDEXL (~2266)

       if (KK > encKDLENss*isubsets ) then
          write(CERR,*) modname,subname, "ERROR: Expected KK <= encKDLENss*isubsets,&
               & but found encKDLENss,subsets, KK:"&
               &,encKDLENss,subsets,KK
          if(present(bfrstatus))then
             bfrstatus=38
             return
          else
             stop 38
          endif
       endif

       !!if (iomfbufrverbosity >= 1) write(COUT,*) modname,subname, "encKDLEN,KK:",encKDLEN,KK

       encKDLEN=KK

       if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
            &"1 iyear:",iyear
       if (iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
            & "npack,ncom",npack,ncom

       ! Populate section 1 with time and date info:
       !Not consistent this way:
       !lsec1( 9) = IYEAR  ! Year ! Fixed for BUFRv2 below
       !lsec1(10) = IMONTH ! Month 
       !lsec1(11) = IDAY   ! Day 
       !lsec1(12) = IHOUR  ! Hour 
       !lsec1(13) = IMIN   ! Minute 

       lsec1( 9) = nint(values(4)) ! Year ! Fixed for BUFRv2 below
       lsec1(10) = nint(values(5)) ! Month 
       lsec1(11) = nint(values(6)) ! Day 
       lsec1(12) = nint(values(7)) ! Hour 
       lsec1(13) = nint(values(8)) ! Minute 

       if(npack.eq.ncom) then
          if(iomfbufrverbosity>=INFO) write(COUT,'(1X,A,A,A,I4,A,I4,A)') modname,subname, &
               & "Encoding message... (", npack," of ",ncom," subsets)"
          if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname, &
               &"Encoding BUFR in version", lsec0(3)
          LSEC3(3)=NPACK

          if(LSEC0(3).lt.4) then ! BUFR format version
             if(iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "(LSEC0(3).LT.4)"
             !LSEC1(17)=255
             !LSEC1(18)=0

             ! Don't mess with the Meteo-France BUFR format:
             !!LSEC1(17)=255      ! From bufr_00030: decode_bufr.F
             !!LSEC1(18)=0        ! From bufr_00030: decode_bufr.F
          endif
          if(LSEC0(3).ge.4) then ! BUFR format version
             if(iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "(LSEC0(3).GE.4)"
             LSEC1(1)=22
             if(iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "changed lsec1(1):",&
                  & lsec1(22),lsec1(22)
          endif
          !LSEC3(4)=0            ! NO COMPRESSION

          if(LSEC0(3).le.3) then ! BUFR format version
             if(iomfbufrverbosity>=LOOP1) write(COUT,*) modname,subname, "(LSEC0(3).LE.3)"
             !!if(IYEAR.gt.2000) then! @WARNING not >=?
             if(IYEAR >= 2000) then
                if(IYEAR.eq.2000) write(COUT,*) modname,subname,&
                     & "Warning: LSEC1(9)=00"
                LSEC1(9)=IYEAR-2000
             else ! 2000-1900=100
                LSEC1(9)=IYEAR-1900
             endif
          else
             LSEC1(9)=IYEAR
          endif

          !IF(OCOMP) LSEC3(4)=64  ! COMPRESSION
          encKBUFL=JBUFL
          if(iomfbufrverbosity>=DEBUG) write(COUT,*)modname,subname&
               &,"2 iyear:",iyear


          ! The call to BUPRQ is very important. If omitted, BUFREN
          ! can result in a corrupt file if section 2 is present and 
          ! is not an ECMWF database key (For the Meteo-France BUFR
          ! it is not a ECMWF db key):

          KPMISS = 1 ! 0 - DEFAULT, PACkS MAX VALUE FOR DATA WIDTH -1 BITS.
          ! 1 - PACKS VALUE AS MISSING VALUE 

          KPRUS  = 1 ! 0 - IF DATA DESCRIPTORS THE SAME REUSE POINTERS
          ! 1 - ALWAYS RECALCULATE POINTERS 

          KOKEY  = 1 ! 0 - DEFAULT, PACKS ECMWF RDB KEY
          ! 1 - PACKS SECTION 2 IF NEEDED BUT NOT LENGTH
          ! OF BUFR MESSAGE IN KEY

          if (iomfbufrverbosity>=INFO2) write(COUT,*) modname,subname, "Calling BUPRQ..."
          call BUPRQ(KPMISS,KPRUS,KOKEY)
          if (iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname, " post BUPRQ"

          if(iomfbufrverbosity>=LOOP2) then
             do ii=1,KEL1
                write(COUT,'(1X,A,I4,A,ES20.5)') "val(",ii,")=",val(ii)
             enddo
          endif

          if(iomfbufrverbosity>=DEBUG) call printsecinfo(lsec0,lsec1,lsec2,lsec3&
               &,lsec4,(/-1,-1,-1,-1,-1,-1,-1,-1,-1/))! don't have lsup

          if(iomfbufrverbosity>=DEBUG) then
             write(COUT,*) modname,subname,"encKTDLEN:",encKTDLEN
             write(COUT,*) modname,subname,"encKTDLST:",encKTDLST
             write(COUT,*) modname,subname,"encKDLEN :",encKDLEN
             !write(COUT,*) modname,subname,"encKDATA(:encKDLEN) :",encKDATA(:encKDLEN)
             write(COUT,*) modname,subname,"encKDATA(:6) :",encKDATA(:6)
             write(COUT,*) modname,subname,"KEL1  :",KEL1
             write(COUT,*) modname,subname,"KVALS :",KVALS
             !write(COUT,*) modname,subname,"VAL :",VAL
             !write(COUT,*) modname,subname,"encCVALS  :",encCVALS
          endif
          if (iomfbufrverbosity>=INFO2) write(COUT,*) modname,subname, "Calling BUFREN..."
          call BUFREN(LSEC0,LSEC1,LSEC2,LSEC3,LSEC4,encKTDLEN,encKTDLST&
               &,encKDLEN,encKDATA,KEL1,KVALS,VAL,encCVALS&
               &,encKBUFL,encKBUFR,KERR)! <- output args

          if(KERR.ne.0) then
             write(CERR,*) modname,subname,'ERROR IS ',KERR
             write(CERR,*) modname,subname,'ERROR DURING ENCODING.'
             if(present(bfrstatus))then
                bfrstatus=KERR
                return
             else
                stop 2
             endif
          endif
          if (iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname, " post BUFREN"
          ILENGTH=encKBUFL*NBYTPW

          if(iomfbufrverbosity>=DEBUG)  write(COUT,*) modname,subname, "debug: encKBUFL", encKBUFL
          if(iomfbufrverbosity>=DEBUG)  write(COUT,*) modname,subname, "debug: nbytpw", nbytpw
          if(iomfbufrverbosity>=DEBUG)  write(COUT,*) modname,subname, "debug: ilength", ILENGTH
          if(iomfbufrverbosity>=DEBUG)  write(COUT,*) modname,subname, "debug: kunitw", kunitw

          if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname, " pre-pbwrite"&
               &, kunitw
          call PBWRITE(KUNITW, encKBUFR, ILENGTH, KRET)
          if(KRET.lt.0) then
             write(CERR,*) modname,subname,'ERROR WRITING INTO TARGET FILE.'
             if(present(bfrstatus))then
                bfrstatus=KRET
                return
             else
                stop 3
             endif
          endif
          if(iomfbufrverbosity>=INFO) write(COUT,*) modname,subname,&
               & 'RECORD WRITTEN INTO FILE j,npack,kret:',j,npack,kret

          NPACK=0
          KKK=0
          KK=0
       endif
    enddo ! do j=1,ksec3(3)

    ! Free mem
    if(allocated(encKDATA))deallocate(encKDATA)

  end subroutine values2bufr

  !> 
  !! Read BUFR file and fill values array
  !<
  subroutine bufr2values(values,jwork,kel,tableVersion,&
       & originatingCenter,iret)
    implicit none
    real(KIND=JPRB),intent(out) ::values(:) !< values array
    integer,intent(in)          ::jwork     !< work array length
    integer,intent(out)         ::kel !< stride of subsets in values
    integer,intent(out)         ::tableVersion !< table version (12)
    integer,intent(out)         ::originatingCenter !<orig. center
    integer,intent(out)         ::iret         !< return value

    integer::kbufr(jbufl) 

    integer::ktdlst(mxdes)        !< data descriptors for BUFR Section 3
    integer::ktdexp(3000)         !< can hold > 2266

    integer::ktdexl
    integer::ktdlen               ! Number of data descriptors
    integer::kbufl
    integer::ksize
    character(len=14)::subname = "bufr2values"

    !dbg!integer::dbgi               !<debug counter

    if(iomfbufrverbosity>=INFO) write(COUT,*) modname,subname,"Reading..." 

    KRQL       = 0
    KREQ(1)    = 0
    KREQ(2)    = 0
    RQV(:)     = RVIND
    KRQ(:)     = NVIND
    KBUFR(:)   = NABSI

    ! Set flags and Bufr table B reference numbers of the requested
    ! elements for partial expansion.
    call BUSRQ(KREQ,KRQL,KRQ,RQV,KRET)
    if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         &'BUSRQ returned:',kret

    ! Set variable to pack big values as missing value indicator
    KPMISS=1
    KPRUS=0
    KOKEY=1
    call BUPRQ(KPMISS,KPRUS,KOKEY)

    ! Read next bufr-record
    KBUFL=JBUFL
    !KSIZE=KBUFL*4
    KSIZE=JBYTE*4

    if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         &' pre-pbbufr:',KUNITR,KSIZE,KBUFL,KRET
    ! PBBUFR updates KBUFL:
    call PBBUFR(KUNITR,KBUFR,KSIZE,KBUFL,KRET)
    if(KRET == -1) then ! EOF
       if(iomfbufrverbosity>=INFO2) write(COUT,*)modname,subname,&
            & "End of file. (EOF)"
       iret=kret
       return
    else if(KRET == -3) then
       if(iomfbufrverbosity>=CRITICAL) write(CERR,*) modname,subname,&
            & 'Error: Array too small for product',&
            & kret
       iret=kret
    else if(KRET < 0) then
       if(iomfbufrverbosity>=CRITICAL) write(CERR,*) modname,subname,&
            &'Error return from PBBUFR', KRET
       iret=kret
       return
    endif
    if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         &'post-pbbufr:',KUNITR,KSIZE,KBUFL,KRET

    ! Sure, why not...:
    iword=kbufl/(jbpw/8)+1

    if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         &' pre-bus012:',iword

    call BUS012(iword,kbufr,ksup,ksec0,ksec1,ksec2,kret)
    if (kret /= 0) then
       if(iomfbufrverbosity>=CRITICAL) write(COUT,*) modname,subname,&
            &'Error return from BUS012', KRET
       iret=kret
       return
    endif

    tableVersion = ksec1( 8) ! Version number of local table used
    originatingCenter = ksec1( 3) !

    if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         &'post-bus012:',iword
    if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         & "ksup(6):",ksup(6)
    kel=jwork/ksup(6)
    !kel=kvals/ksup(6)
    if (kel > kelem) kel=kelem
    !nsubsets = ksup(6) ! Number of subsets

    if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         & '  KEL:',KEL
    if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         & 'KELEM:',KELEM

    ! kvals == jwork
    ! Silence down valgrind:
    ksup=0;ksec0=0;ksec1=0;ksec2=0;ksec3=0;ksec4=0
    CNAMES='';CUNITS=''
    VALUES(:)=rabsi
    CVALS=''
    KRET=0
    call BUFREX(KBUFL,KBUFR&    ! input
         &,KSUP,KSEC0,KSEC1,KSEC2,KSEC3,KSEC4&
         &,KEL&                 ! input
         &,CNAMES&
         &,CUNITS&
         &,jwork&               ! input
         &,VALUES&
         &,CVALS,KRET)

    if (KRET /= 0) then
       write(CERR,*) MODNAME,SUBNAME,'Error return from BUFREX',KRET
       iret=kret
       return
    endif

    if(iomfbufrverbosity>=DEBUG) then
       write(COUT,*) modname,subname, "Post BUFREX:"
       write(COUT,*) modname,subname, "JWORK:",JWORK
       write(COUT,*) modname,subname, "KEL:",KEL
    endif

    if(iomfbufrverbosity>=DEBUG) call printsecinfo(ksec0,ksec1,ksec2,ksec3&
         &,ksec4,ksup)

    ! Get descriptors:
    call BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,KERR) ! all output args
    if(KERR.ne.0) then
       write(CERR,*) modname,subname, 'ERROR IN BUSEL:',KERR
       iret=kerr
       return 
    endif

    if(iomfbufrverbosity>=DEBUG) then
       write(COUT,*) modname,subname, 'BUSEL results'
       write(COUT,*) modname,subname, 'KTDLEN:',ktdlen
       write(COUT,*) modname,subname, 'KTDEXL:',ktdexl
       write(COUT,*) modname,subname, 'KTDLST:'
       write(COUT,*) ktdlst(:ktdlen)
    endif
    
    ! Check all descriptors:
    if (count(KTDLST(:encKTDLEN) /= encKTDLST(:encKTDLEN)) /= 0) then
       write(CERR,*) modname,subname, &
            &"Descriptor list mismatch. Not a Meteo-France BUFR?"
       write(CERR,*)  &
            & "read    KTDLST=",KTDLST(:encKTDLEN)
       write(CERR,*)  &
            & "control KTDLST=",encKTDLST(:encKTDLEN)
       iret=-11
       return
    else
       if(iomfbufrverbosity>=DEBUG)write(COUT,*) modname,subname, &
            &"Descriptor test passed."
    endif

    if(iomfbufrverbosity>=DEBUG) write(COUT,*) modname,subname,&
         &"size(values): ", size(values)

    NRPACK=KSEC3(3)  ! NUMBER OF PACKED OBSERVATIONS

  end subroutine bufr2values


  !> 
  !! Print section info
  !! @param[in] ksec0 
  !! @param[in] ksec1 
  !! @param[in] ksec2 
  !! @param[in] ksec3 
  !! @param[in] ksec4 
  !! @param[in] ksup 
  !! 
  !<
  subroutine printsecinfo(ksec0,ksec1,ksec2,ksec3,ksec4,ksup)
    integer,intent(in)::ksec0(:), ksec1(:), ksec2(:), ksec3(:),&
         & ksec4(:),ksup(:)
    integer::ii

    write(COUT,*) modname, "printsecinfo start:"
    ! -------- print section info
    do ii=1,jsec0
       write(COUT,'(A,I2,A,I12)') 'sec0(',ii,')',KSEC0(ii)
    enddo

    write(COUT,*)

    do ii=1,ksec1(1)    ! ksec1(1)='length of sec1'
       write(COUT,'(A,I2,A,I12)') 'sec1(',ii,')',KSEC1(ii)
    enddo

    write(COUT,*)

    do ii=1,ksec2(1)    ! ksec2(1)='length of sec2'
       write(COUT,'(A,I2,A,I12)') 'sec2(',ii,')',KSEC2(ii)
    enddo

    write(COUT,*)

    do ii=1,jsec3
       write(COUT,'(A,I2,A,I12)') 'sec3(',ii,')',KSEC3(ii)
    enddo

    write(COUT,*)

    do ii=1,jsec4
       write(COUT,'(A,I2,A,I12)') "sec4 ",ii," ",KSEC4(ii)
    enddo

    write(COUT,*)

    do ii=1,jsup
       write(COUT,'(A,I2,A,I12)') "sup  ",ii," ",ksup(ii)
    enddo

    write(COUT,*) modname, "printsecinfo end"
    ! -------- end print section info
  end subroutine printsecinfo

end module iomfbufr


!     Set up aerosols optical parameters for a climatological profile   
      subroutine rttov_cldstr_k(nprofiles,    &
                                & nchannels,    &
                                & lprofiles,    &
                                & profiles  ,   &
                                & profiles_k,   &
                                & coef,         &
                                & ircld,        &
                                & ircld_k,      &
                                & addclouds) 

!     Description:
!     To set up profile-dependent variables for subsequent
!     rt calculations by other subroutines of RTIASI.
!
!     Method:
!
!     Owner:
!     EUMETSAT
!
!     History:
!     Version      Date        Comment
!     1           01/6/2004    Marco Matricardi. ECMWF.
!     2           24/03/2006   Marco Matricardi. ECMWF.
!                              A bug has been fixed tha caused
!                              the computation of a wrong number of
!                              streams in some situation.Also, a new feature
!                              has been introduced that allow to reduce the
!                              number of streams by considering only those
!                              streams whose weight is larger than 
!                              cldstr_threshold. cldstr_threshold is pecified 
!                              in the module rttov_const. By setting 
!                              cldstr_threshold to a negative number, 
!                              all the streams will be processed. 
!                              This feature is used with caution.
!                              In fact, the sum of the weights of all streams
!                              (including the clear one) must be equal to 1.
!                              If some streams are not considered,
!                              this means that the weight of the clear stream 
!                              has to be adjusted. As a consequence, if a too
!                              large value is used for cldstr_threshold,
!                              this can have serious implications for the
!                              accuracy of the results. In conclusion, only 
!                              very small values should be used for 
!                              cldstr_threshold just to remove the streams 
!                              with a very small weight.
!     3           01/07/2006   Marco Matricardi. ECMWF.
!                              Rewritten for RTTOV
!     4           01/03/2007   Removed polarisation R Saunders
!     5           03/12/2009   Fixed bug (Marco Matricardi)
!
!     Code description:
!       Language:              Fortran 90.
!       Software Standards:    "European Standards for Writing and Documenting
!                              Exchangeable Fortran 90 code".
!
!     Module used:

      Use rttov_const, only :   &
        & ncldtyp 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      Use rttov_types, Only :   &
!     Imported Type Definitions:
      & rttov_coef           ,   &
      & profile_Type         ,   &
      & ircld_type 

      Use parkind1   , Only :   &
!     Imported parameters:
     & jpim,jprb 


USE PARKIND1  ,ONLY : JPRB
      IMPLICIT NONE

!       Scalar arguments with intent in:
      logical, intent(in) :: addclouds 
      integer(kind=jpim), intent(in) :: nprofiles
      integer(kind=jpim), intent(in) :: nchannels
      integer(kind=jpim), intent(in) :: lprofiles(nchannels)

!       Array arguments with intent in:

      type(profile_type) , intent(in)  :: profiles(nprofiles)
      type(profile_type) , intent(inout)  :: profiles_k(nchannels)
      type(rttov_coef   ), intent(in)  :: coef
      type(ircld_type)   , intent(inout)  :: ircld
      type(ircld_type)   , intent(inout)  :: ircld_k

!INTF

!     End of subroutine arguments
!       Local scalars:
      INTEGER(Kind=jpim)  :: i,j,istr,ijstr,ilay,ic,jpk

!       Local tangent linear arrays:
      real(Kind=jprb)     :: ntot    (profiles(1)%nlevels)

!       Local direct arrays arrays:
      real(Kind=jprb)     :: ntot_d  (profiles(1)%nlevels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
     

!-----End of header-------------------------------------------------------------

!---------Compute number of streams and cloud distribution in each stream-------

IF (LHOOK) CALL DR_HOOK('RTTOV_CLDSTR_K',0_jpim,ZHOOK_HANDLE)
        do J=1,nchannels

          jpk = lprofiles(j)
          profiles_k(j)%cfrac(:,:)=0._jprb
          loop2: do istr=2,ircld%icount(jpk)-1
            do  i=istr-1,1,-1
              ircld%xstrref1(istr,I,Jpk)=ircld%xstrref(i,Jpk)
              if(ircld%xstrref(I,Jpk)<=ircld%a(istr,Jpk))then
                ircld%xstrref(I+1,Jpk)=ircld%a(istr,Jpk)
                cycle loop2
              else
                ircld%xstrref(i+1,Jpk)=ircld%xstrref(i,Jpk)
              endif
            enddo
            i=0
            ircld%xstrref(I+1,Jpk)=ircld%a(istr,Jpk)
          enddo loop2

          ircld_k%A(:,J)      =0._jprb
          ircld_k%MAXCOV(:,J) =0._jprb
          ircld_k%CLDCFR(:,J) =0._jprb
          ircld_k%XSTRMIN(:,J)=0._jprb
          ircld_k%XSTRMAX(:,J)=0._jprb
          NTOT               (:)=0._jprb

!---------Consider only the streams whose weight is greater than cldstr_threshold-------

          if(ircld%nstreamref(Jpk)/=0_jpim)then
            if(ircld%icounstr(Jpk)/=0_jpim)then

              ircld_k%xstr(ircld%icounstr(Jpk)+1,J)=                           &
                       & ircld_k%xstr(ircld%icounstr(Jpk)+1,J)-ircld_k%xstrclr(j) 
              ircld_k%xstr(1,J)=ircld_k%xstr(1,J)            +ircld_k%xstrclr(j) 

              ircld_k%xstrclr(J)=0._jprb

              DO istr=ircld%icounstr(jpk)+1,1,-1
                if(istr==1)then
                  if(ircld%indexstr(istr,Jpk)/=istr)then
                    ircld_k%xstr(ircld%indexstr(istr,Jpk),J)=                 &
                                    & ircld_k%xstr(ircld%indexstr(istr,Jpk),J)+ &
                                    & ircld_k%xstr(istr,J) 
                    ircld_k%xstr(istr,J)=0._jprb
                  endif
                else
                  ircld_k%xstr(istr-1,J)=ircld_k%xstr(istr-1,j)          + &
                                    & ircld_k%xstr(istr,j) 

                  if((ircld%indexstr(istr-1,Jpk)+1)/=istr)then
                    ircld_k%xstr(ircld%indexstr(istr-1,Jpk)+1,J)=             &
                                & ircld_k%xstr(ircld%indexstr(istr-1,Jpk)+1,J)+ &
                                & ircld_k%xstr(istr,j) 
                  else
                    ircld_k%xstr(ircld%indexstr(istr-1,Jpk)+1,J)=             &
                                & ircld_k%xstr(istr,J) 
                  endif

                  if(ircld%indexstr(istr-1,Jpk)/=istr)then
                    ircld_k%xstr(ircld%indexstr(istr-1,jpk),j)=               &
                                & ircld_k%xstr(ircld%indexstr(istr-1,jpk),j)  - &
                                & ircld_k%xstr(istr,j) 
                  else
                    ircld_k%xstr(ircld%indexstr(istr-1,jpk),j)=               &
                                & -ircld_k%xstr(istr,j) 
                  endif

                  if(((ircld%indexstr(istr-1,jpk)+1)/=istr).and.                &
                                 & (ircld%indexstr(istr-1,Jpk)/=istr))then 
                    ircld_k%xstr(istr,j)=0._jprb
                  endif
                endif
              enddo
            else
              ircld_k%XSTRCLR(J)=0.0_JPRB
            endif
          endif

!---------Compute the weight of the clear stream--------------------------------

          ircld_k%xstr(ircld%nstreamref(jpk)+1,j)= &
              ircld_k%xstr(ircld%nstreamref(jpk)+1,j) - ircld_k%xstrclr(j)
          ircld_k%xstr(1,j)= ircld_k%xstr(1,j)    + ircld_k%xstrclr(j)

!---------Re-arrange the limits of each stream in ascending order---------------

          outer: do i=ircld%iloop(jpk),1,-1
             inner:do istr=ircld%iloopin(i,jpk),1,-1
              if(ircld%xstrref2(i,istr,jpk)==ircld%xstrref2(i,istr+1,jpk))then
                if(ircld%xstrref2(i,istr,jpk)/=1.)then
                  do ijstr=ircld%icount1ref(i,jpk),istr,-1
                    ircld_k%xstr(ijstr +1,j)=ircld_k%xstr(ijstr +1,j)    + &
                           & ircld_k%xstr(ijstr,j) 
                    ircld_k%xstr(ijstr,J)=0._jprb
                  enddo
                endif
              endif
            enddo inner
          enddo outer

          loop1: do istr=ircld%icount(jpk)-1,2,-1
            if(.not.ircld%flag(istr,Jpk))then
              i=0
              ircld_k%a(istr,J)       =ircld_k%a(istr,j)                 + &
                                         & ircld_k%xstr(i+1,j) 
              ircld_k%xstr   (i+1,j)=0._jprb            !
            endif

              do  i=ircld%iflag(istr,jpk),istr-1
                IF(ircld%xstrref1(istr,i,jpk)<=ircld%a(istr,jpk))then
                  ircld_k%a(istr,j)=ircld_k%a(istr,j)+ircld_k%xstr(i+1,j)
                  ircld_k%xstr   (i+1,j)=0._jprb
                else
                  ircld_k%xstr(i,j)=ircld_k%xstr(i,j)+ircld_k%xstr(i+1,j)
                  ircld_k%xstr(i+1,j)=0._jprb
                endif
              enddo
            ircld_k%xstr(istr,j)  = ircld_k%xstr(istr,j)+ircld_k%a(istr,j) 
            ircld_k%a(istr,j)=0._jprb
          enddo loop1

!---------Determine the limits of each stream----------------------------------

          ic=ircld%icount(jpk)
          do ilay=profiles(1)%nlevels,1,-1
            if(ircld%xstrmax(ilay,jpk)/=0._jprb)then
              ic=ic-1
              ircld_k%xstrmax(ilay,j)=ircld_k%xstrmax(ilay,j)            + &
                                        & ircld_k%xstr(ic,j) 
              IC=IC-1
              ircld_k%xstrmin(ilay,j)=ircld_k%xstrmin(ilay,j)            + &
                                        & ircld_k%xstr(ic,j) 
            endif

            if(ircld%xstrminref(ilay,jpk)<0._jprb)then
              ircld_k%xstrmin(ilay,j)=0._jprb
            endif
            ntot(ilay)  = ntot(ilay)+ircld_k%xstrmin(ilay,j)
            ircld_k%cldcfr(ilay,j)= ircld_k%cldcfr(ilay,j)               - &
                                      & ircld_k%xstrmin(ilay,j) 
            ntot(ilay)  = ntot(ilay)+ircld_k%xstrmax(ilay,j)    
          enddo

!---------Compute the cumulative cloud coverage usin the maximum-random---------
!         overlap assumption

          do ilay=profiles(1)%nlevels,1,-1
            if(ircld%cldcfr(ilay,jpk)/=0._jprb)then
              ntot(ilay)=-ntot(ilay)
            else
              ntot(ilay)=0._jprb
            endif
          enddo

          do ilay=profiles(1)%nlevels,2,-1

            if(ircld%ntotref(ilay-1,jpk)==0._jprb.and.                          &
                                     & (1.-ircld%cldcfr(ilay-1,Jpk))==0._jprb)then 
              ircld_k%maxcov(ilay,J)=ircld_k%maxcov(ilay,j)+ntot(ilay)
            else
              ntot(ilay-1)  = ntot(ilay-1)  +ntot(ilay)*ircld%maxcov(ilay,jpk)/ &
                            & (1.-ircld%cldcfr(ilay-1,jpk)) 
              ircld_k%cldcfr(ilay-1,J)= ircld_k%cldcfr(ilay-1,J)         + &
                            & ntot(ilay)*ircld%ntotref(ilay-1,jpk)              * &
                            & ircld%maxcov(ilay,Jpk)                            / &
                            & (1._jprb-ircld%cldcfr(ilay-1,Jpk))**2 
              ircld_k%maxcov(ilay,J)  = ircld_k%maxcov(ilay,j)           + &
                            & ntot(ilay)*ircld%ntotref(ilay-1,jpk)              / &
                            & (1._jprb-ircld%cldcfr(ilay-1,Jpk)) 
            endif

            if((ircld%cldcfr(ilay-1,Jpk)>ircld%cldcfr(ilay,Jpk)))then
              ircld_k%cldcfr(ilay-1,J)=ircld_k%cldcfr(ilay-1,J)          - &
                                         & ircld_k%maxcov(ilay,J) 
              ircld_k%MAXCOV(ilay,J)=0._jprb
            else if((ircld%cldcfr(ilay-1,Jpk)<ircld%cldcfr(ilay,Jpk)))then
              ircld_k%cldcfr(ilay,J)=ircld_k%cldcfr(ILAY,J)              - &
                                       & ircld_k%maxcov(ilay,J) 
              ircld_k%maxcov(ilay,J)=0._jprb
            else if ((ircld%cldcfr(ilay-1,Jpk)==ircld%cldcfr(ilay,Jpk)))then
              ircld_k%cldcfr(ilay,j)=ircld_k%cldcfr(ilay,J)              - &
                                       & ircld_k%maxcov(ilay,J) 
              ircld_k%maxcov(ilay,J)=0._jprb
            endif
          enddo

          ircld_k%cldcfr(1,J)=ircld_k%cldcfr(1,J)-ntot(1)

!---------Compute number of streams and cloud distribution in each stream-------

          do ilay=profiles(1)%nlevels,1,-1
            do i=ncldtyp,1,-1
              if(profiles(jpk)%cfrac(i,ilay)/=0._jprb)then
                profiles_k(j)%cfrac(i,ilay)=profiles_k(j)%cfrac(i,ilay)  + &
                                              & ircld_k%cldcfr(ilay,j) 
              endif
            enddo
          enddo

          ircld_k%CLDCFR (:,j)  =0._jprb
          ircld_k%XSTRMIN(:,j)  =0._jprb
          ircld_k%XSTRMAX(:,j)  =0._jprb
          ntot                    =0._jprb
          ntot_d                  =0._jprb

        enddo

!      ircld_k(:)%xstrclr=0._jprb

IF (LHOOK) CALL DR_HOOK('RTTOV_CLDSTR_K',1_jpim,ZHOOK_HANDLE)
      end subroutine rttov_cldstr_k


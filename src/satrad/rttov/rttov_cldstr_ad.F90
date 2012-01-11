!     Set up aerosols optical parameters for a climatological profile   
      subroutine rttov_cldstr_ad(nprofiles,profiles,profiles_ad,coef,ircld,ircld_ad,addclouds)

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
!     4           03/12/2009   Fixed bug (Marco Matricardi)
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

!       Array arguments with intent in:

      type(profile_type) , intent(in)  :: profiles(nprofiles)
      type(profile_type) , intent(inout)  :: profiles_ad(nprofiles)
      type(rttov_coef   ), intent(in)  :: coef
      type(ircld_type)   , intent(inout)  :: ircld
      type(ircld_type)   , intent(inout)  :: ircld_ad

!INTF
!     End of subroutine arguments



!       Local scalars:
      INTEGER(Kind=jpim)  :: i,j,istr,ijstr,ilay,ic


!       Local tangent linear arrays:
      real(Kind=jprb)     :: ntot    (profiles(1)%nlevels)

!       Local direct arrays arrays:
      real(Kind=jprb)     :: ntot_d  (profiles(1)%nlevels)
REAL(KIND=JPRB) :: ZHOOK_HANDLE


      

!-----End of header-------------------------------------------------------------





!---------Compute number of streams and cloud distribution in each stream-------
IF (LHOOK) CALL DR_HOOK('RTTOV_CLDSTR_AD',0_jpim,ZHOOK_HANDLE)
        do J=1,nprofiles

          profiles_ad(j)%cfrac(:,:)=0._jprb


          loop2: do istr=2,ircld%icount(J)-1
            do  i=istr-1,1,-1
              ircld%xstrref1(istr,I,J)=ircld%xstrref(i,J)
              if(ircld%xstrref(I,J)<=ircld%a(istr,J))then
                ircld%xstrref(I+1,J)=ircld%a(istr,J)
                cycle loop2
              else
                ircld%xstrref(i+1,J)=ircld%xstrref(i,J)
              endif
            enddo
            i=0
            ircld%xstrref(I+1,J)=ircld%a(istr,J)
          enddo loop2

          ircld_ad%A(:,J)      =0._jprb
          ircld_ad%MAXCOV(:,J) =0._jprb
          ircld_ad%CLDCFR(:,J) =0._jprb
          ircld_ad%XSTRMIN(:,J)=0._jprb
          ircld_ad%XSTRMAX(:,J)=0._jprb
          NTOT               (:)=0._jprb


!---------Consider only the streams whose weight is greater than cldstr_threshold-------

          if(ircld%nstreamref(J)/=0_jpim)then
            if(ircld%icounstr(J)/=0_jpim)then

              ircld_ad%xstr(ircld%icounstr(J)+1,J)=                           &
                       & ircld_ad%xstr(ircld%icounstr(J)+1,J)-ircld_ad%xstrclr(j) 
              ircld_ad%xstr(1,J)=ircld_ad%xstr(1,J)         +ircld_ad%xstrclr(j) 

              ircld_ad%xstrclr(J)=0._jprb

              DO istr=ircld%icounstr(j)+1,1,-1
                if(istr==1)then
                  if(ircld%indexstr(istr,J)/=istr)then
                    ircld_ad%xstr(ircld%indexstr(istr,J),J)=                 &
                                    & ircld_ad%xstr(ircld%indexstr(istr,J),J)+ &
                                    & ircld_ad%xstr(istr,J) 
                    ircld_ad%xstr(istr,J)=0._jprb
                  endif
                else
                  ircld_ad%xstr(istr-1,J)=ircld_ad%xstr(istr-1,j)          + &
                                    & ircld_ad%xstr(istr,j) 

                  if((ircld%indexstr(istr-1,J)+1)/=istr)then
                    ircld_ad%xstr(ircld%indexstr(istr-1,J)+1,J)=             &
                                & ircld_ad%xstr(ircld%indexstr(istr-1,J)+1,J)+ &
                                & ircld_ad%xstr(istr,j) 
                  else
                    ircld_ad%xstr(ircld%indexstr(istr-1,J)+1,J)=             &
                                & ircld_ad%xstr(istr,J) 
                  endif

                  if(ircld%indexstr(istr-1,J)/=istr)then
                    ircld_ad%xstr(ircld%indexstr(istr-1,j),j)=               &
                                & ircld_ad%xstr(ircld%indexstr(istr-1,j),j)  - &
                                & ircld_ad%xstr(istr,j) 
                  else
                    ircld_ad%xstr(ircld%indexstr(istr-1,j),j)=               &
                                & -ircld_ad%xstr(istr,j) 
                  endif

                  if(((ircld%indexstr(istr-1,j)+1)/=istr).and.                &
                                 & (ircld%indexstr(istr-1,J)/=istr))then 
                    ircld_ad%xstr(istr,j)=0._jprb
                  endif
                endif
              enddo
            else
              ircld_ad%XSTRCLR(J)=0.0_JPRB
            endif
          endif
write(66,*) 'in cldstr_ad-5'


!---------Compute the weight of the clear stream--------------------------------
          ircld_ad%xstr(ircld%nstreamref(j)+1,j)= &
              ircld_ad%xstr(ircld%nstreamref(j)+1,j) - ircld_ad%xstrclr(j)
          ircld_ad%xstr(1,j)= ircld_ad%xstr(1,j)    + ircld_ad%xstrclr(j)

!---------Re-arrange the limits of each stream in ascending order---------------



          outer: do i=ircld%iloop(j),1,-1
             inner:do istr=ircld%iloopin(i,j),1,-1
              if(ircld%xstrref2(i,istr,j)==ircld%xstrref2(i,istr+1,j))then
                if(ircld%xstrref2(i,istr,j)/=1.)then
                  do ijstr=ircld%icount1ref(i,j),istr,-1
                    ircld_ad%xstr(ijstr +1,j)=ircld_ad%xstr(ijstr +1,j)    + &
                           & ircld_ad%xstr(ijstr,j) 
                    ircld_ad%xstr(ijstr,J)=0._jprb
                  enddo
                endif
              endif
            enddo inner
          enddo outer

write(66,*) 'in cldstr_ad-6'


          loop1: do istr=ircld%icount(j)-1,2,-1
            if(.not.ircld%flag(istr,J))then
              i=0
              ircld_ad%a(istr,J)       =ircld_ad%a(istr,j)                 + &
                                         & ircld_ad%xstr(i+1,j) 
              ircld_ad%xstr   (i+1,j)=0._jprb            !
            endif

              do  i=ircld%iflag(istr,j),istr-1
                IF(ircld%xstrref1(istr,i,j)<=ircld%a(istr,j))then
                  ircld_ad%a(istr,j)=ircld_ad%a(istr,j)+ircld_ad%xstr(i+1,j)
                  ircld_ad%xstr   (i+1,j)=0._jprb
                else
                  ircld_ad%xstr(i,j)=ircld_ad%xstr(i,j)+ircld_ad%xstr(i+1,j)
                  ircld_ad%xstr(i+1,j)=0._jprb
                endif
              enddo
            ircld_ad%xstr(istr,j)  = ircld_ad%xstr(istr,j)+ircld_ad%a(istr,j) 
            ircld_ad%a(istr,j)=0._jprb
          enddo loop1
write(66,*) 'in cldstr_ad-7'


!---------Determine the limits of each stream----------------------------------

          ic=ircld%icount(j)
          do ilay=profiles(1)%nlevels,1,-1
            if(ircld%xstrmax(ilay,j)/=0._jprb)then
              ic=ic-1
              ircld_ad%xstrmax(ilay,j)=ircld_ad%xstrmax(ilay,j)            + &
                                        & ircld_ad%xstr(ic,j) 
              IC=IC-1
              ircld_ad%xstrmin(ilay,j)=ircld_ad%xstrmin(ilay,j)            + &
                                        & ircld_ad%xstr(ic,j) 
            endif

            if(ircld%xstrminref(ilay,j)<0._jprb)then
              ircld_ad%xstrmin(ilay,j)=0._jprb
            endif
            ntot(ilay)  = ntot(ilay)+ircld_ad%xstrmin(ilay,j)
            ircld_ad%cldcfr(ilay,j)= ircld_ad%cldcfr(ilay,j)               - &
                                      & ircld_ad%xstrmin(ilay,j) 
            ntot(ilay)  = ntot(ilay)+ircld_ad%xstrmax(ilay,j)


         

          enddo
write(66,*) 'in cldstr_ad-8'


!---------Compute the cumulative cloud coverage usin the maximum-random---------
!         overlap assumption
 
          do ilay=profiles(1)%nlevels,1,-1
            if(ircld%cldcfr(ilay,j)/=0._jprb)then
              ntot(ilay)=-ntot(ilay)
            else
              ntot(ilay)=0._jprb
            endif
          enddo
write(66,*) 'in cldstr_ad-9'

          do ilay=profiles(1)%nlevels,2,-1

            if(ircld%ntotref(ilay-1,j)==0._jprb.and.                          &
                                     & (1.-ircld%cldcfr(ilay-1,J))==0._jprb)then 
              ircld_ad%maxcov(ilay,J)=ircld_ad%maxcov(ilay,j)+ntot(ilay)
            else
              ntot(ilay-1)  = ntot(ilay-1)  +ntot(ilay)*ircld%maxcov(ilay,j)/ &
                            & (1.-ircld%cldcfr(ilay-1,j)) 
              ircld_ad%cldcfr(ilay-1,J)= ircld_ad%cldcfr(ilay-1,J)         + &
                            & ntot(ilay)*ircld%ntotref(ilay-1,j)              * &
                            & ircld%maxcov(ilay,J)                            / &
                            & (1._jprb-ircld%cldcfr(ilay-1,J))**2 
              ircld_ad%maxcov(ilay,J)  = ircld_ad%maxcov(ilay,j)           + &
                            & ntot(ilay)*ircld%ntotref(ilay-1,j)              / &
                            & (1._jprb-ircld%cldcfr(ilay-1,J)) 
            endif



            if((ircld%cldcfr(ilay-1,J)>ircld%cldcfr(ilay,J)))then
              ircld_ad%cldcfr(ilay-1,J)=ircld_ad%cldcfr(ilay-1,J)          - &
                                         & ircld_ad%maxcov(ilay,J) 
              ircld_ad%MAXCOV(ilay,J)=0._jprb
            else if((ircld%cldcfr(ilay-1,J)<ircld%cldcfr(ilay,J)))then
              ircld_ad%cldcfr(ilay,J)=ircld_ad%cldcfr(ILAY,J)              - &
                                       & ircld_ad%maxcov(ilay,J) 
              ircld_ad%maxcov(ilay,J)=0._jprb
            else if ((ircld%cldcfr(ilay-1,J)==ircld%cldcfr(ilay,J)))then
              ircld_ad%cldcfr(ilay,j)=ircld_ad%cldcfr(ilay,J)              - &
                                       & ircld_ad%maxcov(ilay,J) 
              ircld_ad%maxcov(ilay,J)=0._jprb
            endif
          enddo

          ircld_ad%cldcfr(1,J)=ircld_ad%cldcfr(1,J)-ntot(1)

write(66,*) 'in cldstr_ad-10'

!---------Compute number of streams and cloud distribution in each stream-------

          do ilay=profiles(1)%nlevels,1,-1
            do i=ncldtyp,1,-1
              if(profiles(j)%cfrac(i,ilay)/=0._jprb)then
                profiles_ad(j)%cfrac(i,ilay)=profiles_ad(j)%cfrac(i,ilay)  + &
                                              & ircld_ad%cldcfr(ilay,j) 
              endif
            enddo
          enddo

          ircld_ad%CLDCFR (:,j)  =0._jprb
          ircld_ad%XSTRMIN(:,j)  =0._jprb
          ircld_ad%XSTRMAX(:,j)  =0._jprb
          ntot                    =0._jprb
          ntot_d                  =0._jprb

        enddo

!      ircld_ad(:)%xstrclr=0._jprb

write(66,*) 'in cldstr_ad-11'

IF (LHOOK) CALL DR_HOOK('RTTOV_CLDSTR_AD',1_jpim,ZHOOK_HANDLE)
      end subroutine rttov_cldstr_ad


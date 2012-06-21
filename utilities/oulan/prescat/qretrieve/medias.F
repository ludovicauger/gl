        subroutine medias(nwvcr,nsbea,nbeam,iq_missingbeam,sigma_usable,
     &                    sigma,thet,azimut,s_mean,t_mean,a_mean,n_beam)

        real,dimension(nsbea,nbeam,nwvcr), intent(in)    :: sigma,thet
        real,dimension(nsbea,nbeam,nwvcr), intent(in)    :: azimut
        integer,dimension(nwvcr), intent(in) :: iq_missingbeam
        integer,dimension(nsbea,nbeam,nwvcr), intent(in) :: sigma_usable
        real, dimension(nwvcr,nbeam),intent(out)         :: s_mean
        real, dimension(nwvcr,nbeam),intent(out)         :: t_mean
        real, dimension(nwvcr,nbeam),intent(out)         :: a_mean
        integer, dimension(nwvcr,nbeam),intent(out)      :: n_beam

        integer jbeam,jsbea

        s_mean(:,:) = 0.
        t_mean(:,:) = 0.
        a_mean(:,:) = 0.
        n_beam(:,:) = 0


        do jbeam = 1,nbeam
          do jsbea = 1,nsbea
            where (iq_missingbeam(:).ne.99 .and.
     &          sigma_usable(jsbea,jbeam,:).eq.0)
              s_mean(:,jbeam) = s_mean(:,jbeam)+sigma(jsbea,jbeam,:)
              t_mean(:,jbeam) = t_mean(:,jbeam)+thet(jsbea,jbeam,:)
              a_mean(:,jbeam) = a_mean(:,jbeam)+azimut(jsbea,jbeam,:)
              n_beam(:,jbeam) = n_beam(:,jbeam) + 1
            end where
          enddo
          where (n_beam(:,jbeam).ne.0)
            s_mean(:,jbeam) = s_mean(:,jbeam)/n_beam(:,jbeam)
            t_mean(:,jbeam) = t_mean(:,jbeam)/n_beam(:,jbeam)
            a_mean(:,jbeam) = a_mean(:,jbeam)/n_beam(:,jbeam)
          end where
        enddo

        end

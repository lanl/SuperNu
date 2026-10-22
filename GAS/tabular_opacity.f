* © 2023. Triad National Security, LLC. All rights reserved.
* This program was produced under U.S. Government contract 89233218CNA000001 for Los Alamos National
* Laboratory (LANL), which is operated by Triad National Security, LLC for the U.S. Department of
* Energy/National Nuclear Security Administration. All rights in the program are reserved by Triad
* National Security, LLC, and the U.S. Department of Energy/National Nuclear Security Administration.
* The Government is granted for itself and others acting on its behalf a nonexclusive, paid-up,
* irrevocable worldwide license in this material to reproduce, prepare. derivative works, distribute
* copies to the public, perform publicly and display publicly, and to permit others to do so.
      subroutine tabular_opacity(lgetzbar)
c     ------------------------------------
      use tbxsmod
      use miscmod, only:binsrch
      use elemdatamod, only:elem_data
      use gasmod
      use groupmod
      use physconstmod
      implicit none
      logical, intent(in) :: lgetzbar
************************************************************************
* Interpolate Fontes opacity table
************************************************************************
      integer :: itemp,irho,i,iz,ig,j,jt,ite1,ite2
      real*8 :: massfr, rhopart, temph, rhoh, zbr
      real*8 :: z1, z2, z3, z4, zbrl, zbru
      real*8 :: t1, t2, t3, t4, templ, tempu
      real*8 :: phi1t,phi2t,phi1r,phi2r
      real*8 :: sig1,sig2,sig3,sig4
      real*8,allocatable :: sig(:), zbar_av(:,:)
      real*4,allocatable :: cap1(:),cap2(:),cap3(:),cap4(:)
      real*4,allocatable :: cap(:,:)
c
c-- initialize
      if (lgetzbar) then
        allocate(zbar_av(tb_ntemp,tb_nrho))
      endif
      allocate(sig(gas_ncell))
      allocate(cap1(grp_ng))
      allocate(cap2(grp_ng))
      allocate(cap3(grp_ng))
      allocate(cap4(grp_ng))
      allocate(cap(grp_ng,gas_ncell))
      sig = 0d0
      cap = 0.
c
c-- calculate opacities
      do i=1,gas_ncell
        if(gas_mass(i)<=0d0) cycle
c-- get temperature, do not allow for extrapolation
        itemp=binsrch(gas_temp(i),tb_temp,tb_ntemp,.false.)
        temph=max(gas_temp(i),tb_temp(itemp))
        temph=min(temph,tb_temp(itemp+1))
c-- (optional) average z-bar over composition
        if (lgetzbar) then
c-- get z-bar estimate from function
          zbr = beta_zbar_v1(temph)
c-- cap zbr to max/min ionization
          zbr = min(zbr,3d0)
          zbr = max(zbr,0d0)
c-- average
          zbar_av = 0d0
          do jt=1,tb_nelem
            iz=tb_ielem(jt)
            if(gas_natom1fr(iz,i)<=0d0) cycle
            zbar_av=zbar_av+gas_natom1fr(iz,i)*tb_zbar(:,:,jt)
          enddo
c-- monotonic zbar: make smaller zbar itemp 100.1% the larger zbar at itemp-1
          do irho=1,tb_nrho
            do itemp=2,tb_ntemp
              if(zbar_av(itemp,irho) <= zbar_av(itemp-1,irho)) then
                zbar_av(itemp,irho) = 1.001 * zbar_av(itemp-1,irho)
              endif
            enddo
          enddo
c-- check zbar_av is in fact now monotonic
          do irho=1,tb_nrho
            do itemp=2,tb_ntemp
              if(zbar_av(itemp,irho) <= zbar_av(itemp-1,irho)) then
                stop 'zbar_av still non-monotonic after 1st adjustment'
              endif
            enddo
          enddo
        endif
c-- table abundance for cell
        do jt=1,tb_nelem
          iz=tb_ielem(jt)
          if(gas_natom1fr(iz,i)<=0d0) cycle
c-- mass fraction helper
          massfr=gas_natom1fr(iz,i)*gas_natom(i) *
     &       elem_data(iz)%m*pc_amu/gas_mass(i)
c-- partial density for table interpolation
          rhopart=massfr*gas_rho(i)
c-- search 1d tb arrays for temp-rho point
          irho=binsrch(rhopart,tb_rho,tb_nrho,.false.)
c-- do not allow for extrapolation
          rhoh=max(rhopart,tb_rho(irho))
          rhoh=min(rhoh,tb_rho(irho+1))
c-- density basis functions
          phi1r=log(tb_rho(irho+1)/rhoh) /
     &       log(tb_rho(irho+1)/tb_rho(irho))
          phi2r=1d0-phi1r
c-- (optional) interpolate z-bar for this element
          if (lgetzbar) then
c-- effective temperature at irho
            ite1 = binsrch(zbr,zbar_av(:,irho),tb_ntemp,.false.)
            ite2 = binsrch(zbr,zbar_av(:,irho+1),tb_ntemp,.false.)
c-- derive effective temperature basis from bilinear zbar
            z1 = zbar_av(ite1,irho)
            z2 = zbar_av(ite2,irho+1)
            z3 = zbar_av(ite2+1,irho+1)
            z4 = zbar_av(ite1+1,irho)
            zbrl = z1*phi1r+z2*phi2r
            zbru = z4*phi1r+z3*phi2r
c-- find an effective temperature
            if (zbru == zbrl) then
              stop 'zbru == zbrl'
            endif
            if (phi2t < 0d0) stop 'eff. phi2t < 0'
            if (phi2t > 1d0) then
              write(*,*) 'z1 = ', z1
              write(*,*) 'z2 = ', z2
              write(*,*) 'z3 = ', z3
              write(*,*) 'z4 = ', z4
              write(*,*) 'zbrl = ', zbrl
              write(*,*) 'zbru = ', zbru
              write(*,*) 'zbr = ', zbr
              stop 'eff. phi2t > 1'
            endif
c-- fit temperature with the same bilinear basis
            t1 = tb_temp(ite1)
            t2 = tb_temp(ite2)
            t3 = tb_temp(ite2+1)
            t4 = tb_temp(ite1+1)
            templ = t1*phi1r+t2*phi2r
            tempu = t4*phi1r+t3*phi2r
c-- calculate an effective temperature
            temph = (tempu-templ)*phi2t+templ
          else
            ite1 = itemp
            ite2 = itemp
            templ = tb_temp(itemp)
            tempu = tb_temp(itemp+1)
          endif
c-- temperature basis functions
          phi1t=(tempu-temph)/(tempu-templ)
          phi2t=1d0-phi1t
          if (phi1t < 0d0) stop 'phi1t < 0'
          if (phi1t > 1d0) then
            write(*,*) 'templ = ', templ
            write(*,*) 'tempu = ', tempu
            write(*,*) 'temph = ', temph
            write(*,*) 'phi1t = ', phi1t
            stop 'phi1t > 1'
          endif
          if (phi2t < 0d0) stop 'phi2t < 0'
          if (phi2t > 1d0) stop 'phi2t > 1'
c-- 2d bilinear interpolation in temp-rho
c-- scattering
          sig1=tb_sig(ite1,irho,jt)*phi1t*phi1r
          sig2=tb_sig(ite2,irho+1,jt)*phi1t*phi2r
          sig3=tb_sig(ite2+1,irho+1,jt)*phi2t*phi2r
          sig4=tb_sig(ite1+1,irho,jt)*phi2t*phi1r
          sig(i)=sig1+sig2+sig3+sig4
c-- absorption
          cap1=tb_cap(:,ite1,irho,jt)*sngl(phi1t*phi1r)
          cap2=tb_cap(:,ite2,irho+1,jt)*sngl(phi1t*phi2r)
          cap3=tb_cap(:,ite2+1,irho+1,jt)*sngl(phi2t*phi2r)
          cap4=tb_cap(:,ite1+1,irho,jt)*sngl(phi2t*phi1r)
          cap(:,i)=cap1+cap2+cap3+cap4
c-- add macroscopic opacity to total
          gas_sig(i)=gas_sig(i)+rhopart*sig(i)
          gas_cap(:,i)=gas_cap(:,i)+sngl(rhopart)*cap(:,i)
        enddo
      enddo
c
c-- sanity check (duplicated from physical_opacity)
c-- scattering
      j = 0
      do i=1,gas_ncell
       if(gas_mass(i)<=0d0) cycle
       if(gas_sig(i)==0d0) j = ior(j,1)
       if(gas_sig(i)<0d0) j = ior(j,2)
       if(gas_sig(i)/=gas_sig(i)) j = ior(j,4)
       if(gas_sig(i)>huge(gas_sig)) j = ior(j,8)
      enddo !i
      if(iand(j,1)/=0) write(0,*) 'opacity_calc: some sig==0'
      if(iand(j,2)/=0) write(0,*) 'opacity_calc: some sig<0'
      if(iand(j,4)/=0) write(0,*) 'opacity_calc: some sig==NaN'
      if(iand(j,8)/=0) write(0,*) 'opacity_calc: some sig==inf'
c-- refine sanity check
      if(j>0) then
       j = 0
       do i=1,gas_ncell
        if(gas_mass(i)<=0d0) cycle
        do ig=1,grp_ng
         if(gas_sig(i)/=0d0) j = ior(j,1)
         if(gas_sig(i)>=0d0) j = ior(j,2)
         if(gas_sig(i)==gas_sig(i)) j = ior(j,4)
         if(gas_sig(i)<=huge(gas_sig)) j = ior(j,8)
        enddo !ig
       enddo !i
       if(iand(j,1)==0) write(0,*) 'opacity_calc: all sig==0'
       if(iand(j,2)==0) write(0,*) 'opacity_calc: all sig<0'
       if(iand(j,4)==0) write(0,*) 'opacity_calc: all sig==NaN'
       if(iand(j,8)==0) write(0,*) 'opacity_calc: all sig==inf'
      endif
c-- absorption
      j = 0
      do i=1,gas_ncell
       if(gas_mass(i)<=0d0) cycle
       do ig=1,grp_ng
        if(gas_cap(ig,i)==0.) j = ior(j,1)
        if(gas_cap(ig,i)<0.) j = ior(j,2)
        if(gas_cap(ig,i)/=gas_cap(ig,i)) j = ior(j,4)
        if(gas_cap(ig,i)>huge(gas_cap)) j = ior(j,8)
       enddo !ig
      enddo !i
      if(iand(j,1)/=0) write(0,*) 'opacity_calc: some cap==0'
      if(iand(j,2)/=0) write(0,*) 'opacity_calc: some cap<0'
      if(iand(j,4)/=0) write(0,*) 'opacity_calc: some cap==NaN'
      if(iand(j,8)/=0) write(0,*) 'opacity_calc: some cap==inf'
c-- refine sanity check
      if(j>0) then
       j = 0
       do i=1,gas_ncell
        if(gas_mass(i)<=0d0) cycle
        do ig=1,grp_ng
         if(gas_cap(ig,i)/=0.) j = ior(j,1)
         if(gas_cap(ig,i)>=0.) j = ior(j,2)
         if(gas_cap(ig,i)==gas_cap(ig,i)) j = ior(j,4)
         if(gas_cap(ig,i)<=huge(gas_cap)) j = ior(j,8)
        enddo !ig
       enddo !i
       if(iand(j,1)==0) write(0,*) 'opacity_calc: all cap==0'
       if(iand(j,2)==0) write(0,*) 'opacity_calc: all cap<0'
       if(iand(j,4)==0) write(0,*) 'opacity_calc: all cap==NaN'
       if(iand(j,8)==0) write(0,*) 'opacity_calc: all cap==inf'
      endif
c
c-- remove opacity helpers from heap
      if (allocated(zbar_av)) deallocate(zbar_av)
      deallocate(sig)
      deallocate(cap,cap1,cap2,cap3,cap4)
c
      contains
c
      elemental function beta_zbar_v1(t)
      real*8 :: beta_zbar_v1
      real*8,intent(in) :: t
      beta_zbar_v1 = 2.85*log10(t)-8.74
      end function beta_zbar_v1
c
      end subroutine tabular_opacity

!  Unsteady_Eulag_aggregates.f90 
!
!  FUNCTIONS:
!  Unsteady_Eulag_aggregates - Entry point of console application.
!

!****************************************************************************
!
!  PROGRAM: Unsteady_Eulag_aggregates
!
!  PURPOSE:  Entry point for the console application.
!
!****************************************************************************

    program Unsteady_Eulag_aggregates
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan

    implicit none
    
    real(kind=8):: Sp0
    integer:: i, j, k, n, m, nt, ni, ii, iii, jj, kk, nl, nr, np, istart, iRe
    integer:: n_data1, n_data2, vartime, flag1, flag2, flag3, flag, flag4, flagRe
    integer:: it, ntime, const
    real(kind=4):: aj, bj, Re, nu, g, Cd, Recur, wp11, wpi, wpi1, wpi2, wpn, wpn1, wpn2, Aij, Aij1, Aij2, dt2, dz2, dz22, Spn
    real(kind=4):: countzj, count1j, count2j, count3j, Sp_cur1ij, Sp_cur2ij, Sp_cur3ij, Sp_cur1ij1, Sp_cur2ij1, Sp_cur3ij1, Sp_cur1ij2, Sp_cur2ij2, Sp_cur3ij2, Aijwpi2, Aijwpi, Aij1wpi, Aij1wpi1
    real(kind=4):: k11, k21, k31, k41, k12, k22, k32, k42, k13, k23, k33, k43, lll, p1, p2, p3
    real(kind=4):: m1, m2, m3, m4, x, y, dlim, dmin, dmax, mlim1, mlim2, mlim3, Cm, ratio, dstart, dend, a123, time1, time2, time3 
    real(kind=4)::  dp, roa, da, row, V1, V2, V3, V, ro1, ro2, ro3, pi
    real (kind=4):: time, dt, ttime, dtsave, dtime, Time_end, null, T1, O1,  T2, O2, T3, O3, T4, O4
    real (kind=4):: gamma11, gamma12, gamma13, gamma21, gamma22, gamma23, gamma31, gamma32, gamma33, gamma41, gamma42, gamma43
     real(kind=4):: a1, b1, Cr1,  Tref1, Q101, K_O21, a2, b2, Cr2,  Tref2, Q102, K_O22, a3, b3, Cr3,  Tref3, Q103, K_O23 
    real (kind=4):: Cw, sigma, eta, M0, gamma0, psi
    real (kind=4):: dM0xCm, M0xCm1, M0xCm2, M0xCm3, dM0xCm1, dM0xCm2, dM0xCm3, sigma_eps, t_max, Source_term1, Source_term2, Source_term3, dtsave1, dtsave2
    real (kind=4):: epsilon1,epsilon2,epsilon3,  eps_max1, eps_min1,  eps_max2, eps_min2,  eps_max3, eps_min3
    real(kind=4)::  wp2, dwp2,  H, dz, temp, dd0, Z_measur, Sp_measur, Fd_measur, Flux1, Flux2, Flux3
    real (kind=4), allocatable:: O2_conc(:), T(:), d2Tdt(:), d2O2dt(:), d2wpdt(:,:), T_data(:), O2_data(:), Ai(:, :)
    real (kind=4), allocatable:: Sp_norm(:), Fd_norm(:), wp(:,:),  wp_interp(:,:), Total_Sp(:), Total_Fd(:)
   real (kind = 4), allocatable:: Total_Sp1(:), Total_Fd1(:), Total_Sp2(:), Total_Fd2(:), Total_Sp3(:), Total_Fd3(:)
    real (kind = 4), allocatable:: d0(:), z(:, :), z1(:),Zgrid(:),Zgrid1(:), Z_data1(:), Z_data2(:) ! d3wpdt(:, :), dwp_interp(:, :),
    real (kind = 4), allocatable::  gamma_z1(:, :), gamma_z2(:, :), gamma_z3(:, :), d(:)
    real (kind = 4), allocatable::  mass1(:), mass2(:), mass3(:)
!    real (kind = 4), allocatable::  d_interp1(:, :), d_interp2(:, :), d_interp3(:, :)
    real (kind = 4), allocatable::  Sp_cur1(:,:),Sp_next1(:,:), Sp_cur2(:,:),Sp_next2(:,:), Sp_cur3(:,:), Sp_next3(:,:), gamma_interp1(:, :), gamma_interp2(:, :), gamma_interp3(:, :)
    real (kind = 4), allocatable::  d2gammadt1(:, :), d2gammadt2(:, :), d2gammadt3(:, :) 
    real (kind = 4), allocatable::  wp0(:)
    integer, allocatable:: countz(:), count1(:), count2(:), count3(:)
    common /cm1/Cw, sigma, eta, n_data1, n_data2, vartime
 
    Cw=0.
    Cm=0.
    
    namelist /Inp1D/ H, n, ni, n_data1, n_data2, ro1, ro2, ro3, vartime, a1, a2, a3, b1, b2, b3, Cr1, Cr2, Cr3, Q101, Q102, Q103, Cw, K_O21, K_O22, K_O23, sigma, eta, const, eps_max1, eps_min1, eps_max2, eps_min2, eps_max3, eps_min3,  p1, p2, p3, nu, time1, time2,Time_end, dtime, dtsave1, dtsave2, dstart, dend, dp, Tref1, Tref2, Tref3, Z_measur, Sp_measur, Fd_measur
 
   ! namelist /Inp1D/ H, n, ni, n_data1, n_data2, vartime, a, b, Cr, Q10, Cw, K_O2, sigma, eta, const, eps_max, eps_min, time1, time2, Time_end, dtime, dtsave1, dtsave2, sigma_eps, dstart, dend, Tref, Z_measur, Sp_measur, Fd_measur, M0xCm0
 
    open(1111,file='Input.nml',form='formatted')
    read(1111,Inp1D)
    
    time = 0.
    allocate(gamma_z1(int(2*n), ni+1), gamma_z2(int(2*n), ni+1), gamma_z3(int(2*n), ni+1), d(int(2*n)))
    allocate(gamma_interp1(n+1, ni+1), gamma_interp2(n+1, ni+1), gamma_interp3(n+1, ni+1))
    allocate(d2gammadt1(int(2*n), ni+1), d2gammadt2(int(2*n), ni+1), d2gammadt3(int(2*n), ni+1))
!    allocate(d_interp1(n+1, ni+1), d_interp2(n+1, ni+1), d_interp3(n+1, ni+1))
    allocate(Sp_cur1(n+1, ni+1), Sp_next1(n+1, ni+1), Sp_cur2(n+1, ni+1),Sp_next2(n+1, ni+1), Sp_cur3(n+1, ni+1),Sp_next3(n+1, ni+1))
    allocate(Total_Sp1(n+1), Total_Fd1(n+1), Total_Sp2(n+1), Total_Fd2(n+1), Total_Sp3(n+1), Total_Fd3(n+1))
    allocate(mass1(int(2*n)), mass2(int(2*n)), mass3(int(2*n)))
    allocate(Zgrid(n+1),Zgrid1(n+1), wp_interp(n+1, ni+1), Total_Sp(n+1), Total_Fd(n+1), Ai(n+1, ni+1))
    allocate(O2_conc(n+1), T(n+1), d2Tdt(n_data1), O2_data(n_data2), d2O2dt(n_data2), d2wpdt(int(2*n), ni+1), T_data(n_data1)) 
    !allocate(d3wpdt(int(2*n), ni+1)) !, dwp_interp(n+1, ni+1))  
    allocate(z(int(2*n), ni+1),  z1(int(2*n)), wp(int(2*n), ni+1), Sp_norm(n+1), Fd_norm(n+1), Z_data1(n_data1), Z_data2(n_data2))
    allocate(countz(ni+1), count1(ni+1), count2(ni+1), count3(ni+1), wp0(ni+1))
    dtsave = dtsave1
    dz = (H-Z_measur)/n
    
    dd0 = (dend-dstart)/ni
    ntime = floor(Time_end/dtime) + 1
    time3= 0
    allocate(d0(ni+1))
    
    d0 = 0.     !particle size spectrum from d_min to d_max
    
    do i = 1, ni+1
        d0(i) = dstart + dd0*(i-1)
    enddo    
    
    pi = 3.14
    flag1 = 1.
    flag2 = 1.
    flag3 = 1.
    flag = 1.
    dlim = (0.01*dstart)
    V = dlim**3*pi/6.
    V1 = p1*V
    V2 = p2*V
    V3 = p3*V
    mlim1 = V1*ro1
    mlim2 = V2*ro2
    mlim3 = V3*ro3
    null = 0.
    
    
    row = 1027.
    g = 9.8
    Zgrid = 0. !regular Z coordinate, m
    d = 0.     !diameter d_i of some size class i, m
    mass1 = 0.     !diameter d_i of some size class i, m
    mass2 = 0.     !diameter d_i of some size class i, m
    mass3 = 0.     !diameter d_i of some size class i, m
    z = 0.     !irregular z-coordinate z*, m
    wp = 0.    !particle settling velocity, wp, m/s
    Sp_cur1 = 0.    !Particulate organic matter concentration of some size class i, Sp_i, kg/m^3
    Sp_cur2 = 0.    !Particulate organic matter concentration of some size class i, Sp_i, kg/m^3
    Sp_cur3 = 0.    !Particulate organic matter concentration of some size class i, Sp_i, kg/m^3
 !Particulate organic matter concentration of some size class i, Sp_i, kg/m^3
    Sp_next1 = 0.
    Sp_next2 = 0.
    Sp_next3 = 0.
 
    gamma_z1 = 0. !degradation rate gamma, 1/s
    gamma_z2 = 0. !degradation rate gamma, 1/s
    gamma_z3 = 0. !degradation rate gamma, 1/s
    !Normalized POM concentration Sp and flux Fd (kg/(m^2*s))
    Sp_norm = 0.
    Fd_norm = 0
    Zgrid = 0. !regular Z coordinate, m
    d = 0.     !diameter d_i of some size class i, m
    z = 0.     !irregular z-coordinate z*, m
    wp = 0.    !particle settling velocity, wp, m/s
    
    O2_conc = 0. !Oxygen concentration, kg/m^3 
    T = 0.       !Temperature, C
    !Measurements data
    O2_data = 0.
    T_data = 0.
    !Derivatives
    d2Tdt = 0. 
    d2O2dt = 0.
    d2wpdt = 0.
    d2gammadt1 = 0.
    d2gammadt2 = 0.
    d2gammadt3 = 0.
    !interpolated over regular Z-grid values
    wp_interp = 0. 
   ! dwp_interp = 0.
    gamma_interp1 = 0.
    gamma_interp2 = 0.
    gamma_interp3 = 0.
    countz = 0
    !Total POM concentration and flux (calculated using numerical integration)
    Total_Sp = 0. !Total POM concentration Sp, kg/m^3
    Total_Fd = 0. !Total POM flux Fd, kg/(m^2*s)
    Total_Sp1 = 0. !Total POM concentration Sp, kg/m^3
    Total_Fd1 = 0. !Total POM flux Fd, kg/(m^2*s)
    Total_Sp2 = 0. !Total POM concentration Sp, kg/m^3
    Total_Fd2 = 0. !Total POM flux Fd, kg/(m^2*s)
    Total_Sp3 = 0. !Total POM concentration Sp, kg/m^3
    Total_Fd3 = 0. !Total POM flux Fd, kg/(m^2*s)
    
    open(1, file = "Temperature.dat", status='old', form='formatted', action='read')

    do i = 1, n_data1
        read(1, *) Z_data1(i), T_data(i)
    enddo
    close(1)
    
    open(1, file = "O2 concentration.dat", status='old', form='formatted', action='read')
    do i = 1, n_data2
        read(1, *) Z_data2(i), O2_data(i)
    enddo
    close(1)
   
    call spline(Z_data1, T_data, n_data1, null, null,d2Tdt)
    call spline(Z_data2, O2_data, n_data2, null, null,d2O2dt)
    
    do i = 1, n+1
        Zgrid(i) = Z_measur+(i-1)*dz
        call splint(Z_data1, T_data, d2Tdt, n_data1, Zgrid(i), T(i))
        call splint(Z_data2, O2_data, d2O2dt, n_data2, Zgrid(i), O2_conc(i))
    enddo 
    do i = 1, n+1
        Zgrid1(i) = (i-1)*dz
    enddo
    Ai = 0.
    
    z = 0.  

    OPEN(2028,FILE="Epsilon.txt")
    
 do j = 1, ni+1, 1
    z(j, 1) = Zgrid(1)
    
    d = 0. 
    z(1, j) = Zgrid(1)
    d(1) = d0(j)
    V = (d0(j)**3.)*pi/6.
    V1 = p1*V
    V2 = p2*V
    V3 = p3*V
    
    mass1(1) = V1*ro1
    mass2(1) = V2*ro2
    mass3(1) = V3*ro3
    
    roa = (ro1*V1+ro2*V2+ro3*V3)/V
    if (j.eq.1) then
        wp(1, j) = (roa-row)*g*dp**2*(d(1)/dp)**eta/18/row/nu
        wp0(1) = wp(1, j)
    Recur = 0.
    else 
        Re = wp0(j-1)*d0(j-1)/nu
        Recur = Re
        Cd = 24./Re + 6./(1+Re**0.5) + 0.4
        wp(1, j) = ((4*(roa-row)*g*d(1))/(3.*row*Cd))**0.5
        wp0(j) = wp(1, j)
    endif    
    Re =  wp(1, j)*d(1)/nu 
    iRe = 0
!    if (Re.gt.0.1) then
        do while (abs(Recur - Re)/Recur.gt.0.0)   
            Recur = Re
            Cd = 24./Re + 6./(1+Re**0.5) + 0.4
            wp(1, j) = ((4*(roa-row)*g*d(1))/(3.*row*Cd))**0.5
            Re = wp(1, j)*d(1)/nu
            iRe = iRe+1
        enddo
        
     wp0(j) = wp(1, j)
!    endif
    !5. !0.01
    Cd = 24./Re + 6./(1+Re**0.5) + 0.4
    

    i = 0
    call gamma_func(a1, b1, Cr1,  Tref1, Q101, K_O21,  time, T1, O1, gamma_z1(1, j))
    call gamma_func(a2, b2, Cr2,  Tref2, Q102, K_O22, time, T1, O1, gamma_z2(1, j))
    call gamma_func(a3, b3, Cr3,  Tref3, Q103, K_O23, time, T1, O1, gamma_z3(1, j))
    if ((mass1(1)-dz*gamma_z1(1, j)*mass1(1)/wp(1, j)).gt.0) then
        dt = dz/wp(1, j)
    else
        dt = int(mass1(1)/gamma_z1(1, j)/mass1(1)/1.5)
    endif
    
count1(j) = n+1
count2(j) = n+1
count3(j) = n+1
countz(j) = n+1
flag1= 1.
flag2 = 1.
flag3 = 1.
flag = 1.
ii = 1
!roarr(1) = roa

i = 0
do while ((z(i+1, j).le.H))
    i = i+1   
    call splint(Z_data1, T_data, d2Tdt, n_data1,z(i, j), T1)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(i, j), O1)
    call gamma_func(a1, b1, Cr1,  Tref1, Q101, K_O21,  time, T1, O1, gamma_z1(i, j))
    call gamma_func(a2, b2, Cr2,  Tref2, Q102, K_O22, time, T1, O1, gamma_z2(i, j))
    call gamma_func(a3, b3, Cr3,  Tref3, Q103, K_O23, time, T1, O1, gamma_z3(i, j))
    
    k11 = -gamma_z1(i, j)*mass1(i)
    k12 = -gamma_z2(i, j)*mass2(i)
    k13 = -gamma_z3(i, j)*mass3(i)
    V1 = mass1(i)/ro1
    V2 = mass2(i)/ro2
    V3 = mass3(i)/ro3
    V = V1+V2+V3
    roa = (ro1*V1+ro2*V2+ro3*V3)/V
    da = d(i)
    m1 = wp(i, j) !((4*(roa-row)*g*da)/(3.*row*Cd))**0.5     !(4.*(roa-row)*g*dp**(3.-sigma)*da**(bj+sigma-2.)/3./row/aj/nu**bj)**(1./(2.-bj)) !(roa-row)*g*dp**2*(da/dp)**eta/18/row/nu !(4.*(roa-row)*g*dp**(3.-sigma)*da**(bj+sigma-2.)/3./row/aj/nu**bj)**(1./(2.-bj))
    
    call splint(Z_data1, T_data, d2Tdt, n_data1, z(i, j)+dt*m1*0.5, T2)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(i, j)+dt*m1*0.5, O2)
    call gamma_func(a1, b1, Cr1,  Tref1, Q101, K_O21, time+dt*0.5, T2, O2, gamma21)
    call gamma_func(a2, b2, Cr2,  Tref2, Q102, K_O22, time+dt*0.5, T2, O2, gamma22)
    call gamma_func(a3, b3, Cr3,  Tref3, Q103, K_O23, time+dt*0.5, T2, O2, gamma23)
    
    k21 = -gamma21*(mass1(i)+dt*k11*0.5)
    k22 = -gamma22*(mass2(i)+dt*k12*0.5)
    k23 = -gamma23*(mass3(i)+dt*k13*0.5)
    
    if (flag1.gt.0) then
        V1 = (mass1(i)+dt*k11*0.5)/ro1
    else
        V1 = 0.
    endif
    
    
    if (flag2.gt.0) then
        V2 = (mass2(i)+dt*k12*0.5)/ro2
    else
        V2 = 0.
    endif
    
    
    if (flag3.gt.0) then
        V3 = (mass3(i)+dt*k13*0.5)/ro3
    else
        V3 = 0.
    endif
    
    V = V1+V2+V3
    roa = (ro1*V1+ro2*V2+ro3*V3)/V
    da = (V*6./pi)**(1./3.)
    if (da.eq.0) then
        m2 = 0.
    else
        m2 = ((4*(roa-row)*g*da)/(3.*row*Cd))**0.5  !(4.*(roa-row)*g*dp**(3.-sigma)*(da**((bj+sigma-2.)))/3./row/aj/nu**bj)**(1./(2.-bj)) !(roa-row)*g*dp**2*(da/dp)**eta/18/row/nu !(4.*(roa-row)*g*dp**(3.-sigma)*(da**((bj+sigma-2.)))/3./row/aj/nu**bj)**(1./(2.-bj))
    endif
    call splint(Z_data1, T_data, d2Tdt, n_data1, z(i, j)+dt*m2*0.5, T3)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(i, j)+dt*m2*0.5, O3)
    call gamma_func(a1, b1, Cr1,  Tref1, Q101, K_O21,time+dt*0.5, T3, O3, gamma31)
    call gamma_func(a2, b2, Cr2,  Tref2, Q102, K_O22, time+dt*0.5, T3, O3, gamma32)
    call gamma_func(a3, b3, Cr3,  Tref3, Q103, K_O23, time+dt*0.5, T3, O3, gamma33)
    
    k31 = -gamma31*(mass1(i)+dt*k21*0.5)
    k32 = -gamma32*(mass2(i)+dt*k22*0.5)
    k33 = -gamma33*(mass3(i)+dt*k23*0.5)
    
    if (flag1.gt.0) then
        V1 = (mass1(i)+dt*k21*0.5)/ro1
    else
        V1 = 0.
    endif
!    
    if (flag2.gt.0) then
        V2 = (mass2(i)+dt*k22*0.5)/ro2
    else
        V2 = 0.
    endif
    
    if (flag3.gt.0) then
        V3 = (mass3(i)+dt*k23*0.5)/ro3
    else
        V3 = 0.
    endif
    V = V1+V2+V3
    roa = (ro1*V1+ro2*V2+ro3*V3)/V
    
    da = (V*6./pi)**(1./3.)
   
    if (da.eq.0) then
        m3 = 0.
    else
        m3 =((4*(roa-row)*g*da)/(3.*row*Cd))**0.5  !(4.*(roa-row)*g*dp**(3.-sigma)*(da**(bj+sigma-2.))/3./row/aj/nu**bj)**(1./(2.-bj)) !(roa-row)*g*dp**2*(da/dp)**eta/18/row/nu !(4.*(roa-row)*g*dp**(3.-sigma)*(da**(bj+sigma-2.))/3./row/aj/nu**bj)**(1./(2.-bj))
    endif
    
    call splint(Z_data1, T_data, d2Tdt, n_data1, z(i, j)+dt*m3, T4)
    call splint(Z_data2, O2_data, d2O2dt, n_data2, z(i, j)+dt*m3, O4)
    call gamma_func(a1, b1, Cr1,  Tref1, Q101, K_O21, time+dt, T4, O4, gamma41)
    call gamma_func(a2, b2, Cr2,  Tref2, Q102, K_O22, time+dt, T4, O4, gamma42)
    call gamma_func(a3, b3, Cr3,  Tref3, Q103, K_O23, time+dt, T4, O4, gamma43)
    
    k41 = -gamma41*(mass1(i)+dt*k31)
    k42 = -gamma42*(mass2(i)+dt*k32)
    k43 = -gamma43*(mass3(i)+dt*k33)
    
    
    if (flag1.gt.0) then
        V1 = (mass1(i)+dt*k31)/ro1
    else
        V1 = 0.
    endif
    
    if (flag2.gt.0) then
        V2 = (mass2(i)+dt*k32)/ro2
    else
        V2 = 0.
    endif
    
    if (flag3.gt.0) then
        V3 = (mass2(i)+dt*k32)/ro3
    else
        V3 = 0.
    endif
    V = V1+V2+V3
    roa = (ro1*V1+ro2*V2+ro3*V3)/V
    da = (V*6./pi)**(1./3.)
    
    if (da.eq.0) then
        m4 = 0.
    else
        m4 = ((4*(roa-row)*g*da)/(3.*row*Cd))**0.5  !(4.*(roa-row)*g*dp**(3.-sigma)*(da**(bj+sigma-2.))/3./row/aj/nu**bj)**(1./(2.-bj)) !(roa-row)*g*dp**2*(da/dp)**eta/18/row/nu !(4.*(roa-row)*g*dp**(3.-sigma)*(da**(bj+sigma-2.))/3./row/aj/nu**bj)**(1./(2.-bj))
    endif
    if (flag1.gt.0) then
        mass1(i+1) = mass1(i) + dt*(k11 + 2.*k21 + 2.*k31 + k41)/6.
    else
        mass1(i+1) = 0.
    endif
    
    if (flag2.gt.0) then
        mass2(i+1) = mass2(i) + dt*(k12 + 2.*k22 + 2.*k32 + k42)/6.
    else
        mass2(i+1) = 0.
    endif
    
    if (flag3.gt.0) then
        mass3(i+1) = mass3(i) + dt*(k13 + 2.*k23 + 2.*k33 + k43)/6.
    else
        mass3(i+1) = 0.
    endif
    
    if (mass1(i+1).lt.mlim1) then
        flag1 = 0.
        mass1(i+1) = 0.
        count1(j) = i
    endif
    if (mass2(i+1).lt.mlim2) then
        flag2 = 0.
        mass2(i+1) = 0.
        count2(j) = i
    endif
    if (mass3(i+1).lt.mlim3) then
        flag3 = 0.
        mass3(i+1) = 0.
        count3(j) = i
    endif
    
    V1 = (mass1(i+1))/ro1
    V2 = (mass2(i+1))/ro2
    V3 = (mass3(i+1))/ro3
    V = V1+V2+V3
    roa = (ro1*V1+ro2*V2+ro3*V3)/V
   
    d(i+1)  = (V*6/pi)**(1./3.)
    
    time = time + dt
    if (d(i+1).lt.dlim) then
        flag = 0.
        d(i+1) = 0.
        countz(j) = i+1
        exit
    endif

    Recur = Re
    wp(i+1, j) = ((4*(roa-row)*g*d(i+1))/(3.*row*Cd))**0.5 !(4.*(roa-row)*g*dp**(3.-sigma)*d(i+1)**(bj+sigma-2.)/3./row/aj/nu**bj)**(1./(2.-bj)) !(roa-row)*g*dp**2*(d(i+1)/dp)**eta/18/row/nu !(4.*(roa-row)*g*dp**(3.-sigma)*d(i+1)**(bj+sigma-2.)/3./row/aj/nu**bj)**(1./(2.-bj))
    Re = wp(i+1, j)*d(i+1)/nu
    iRe = 0
    do while (abs(Recur - Re)/Recur.gt.0.0)   
        Recur = Re
        Cd = 24./Re + 6./(1+Re**0.5) + 0.4
        wp(i+1, j) = ((4*(roa-row)*g*d(i+1))/(3.*row*Cd))**0.5
        Re = wp(i+1, j)*d(i+1)/nu
        iRe = iRe+1
    enddo
    
    Cd = 24./Re + 6./(1+Re**0.5) + 0.4
    
    z(i+1, j) = z(i, j) + dt*(m1 + 2.*m2 + 2.*m3 + m4)/6.

        if ((mass1(i)-dz*gamma_z1(i, j)*mass1(i)/wp(i+1, j)).gt.0.and.(mass2(i)-dz*gamma_z2(i, j)*mass2(i)/wp(i+1, j)).gt.0.and.(mass3(i)-dz*gamma_z3(i, j)*mass3(i)/wp(i+1, j)).gt.0) then
            dt = dz/wp(i+1, j)
        endif
!    roarr(i+1) = roa

enddo

if (ieee_is_nan(z(i+1, j)).or.z(i+1, j).eq.0) then
    m = i
else
    m = i+1
endif

time = 0 

if (z(m, j).gt.Zgrid(n+1)) then
    countz(j) = n+1
else
    do ii = 1, n+1, 1
        if (Zgrid(ii).gt.z(m, j)) then
            countz(j)  = ii-1
            exit
        endif
    enddo 
endif
if (flag1.eq.1) then
    count1(j) = countz(j)
else
    if (count1(j).gt.m) then
        count1(j) = countz(j)
    else
        do ii = 1, n+1, 1
            if (Zgrid(ii).gt.z(count1(j), j)) then
                count1(j)  = ii-1
                exit
            endif
        enddo 
    endif 
endif

if (flag2.eq.1) then
    count2(j) = countz(j)
else
    if (count2(j).gt.m) then
        count2(j) = countz(j)
    else
        do ii = 1, n+1, 1
            if (Zgrid(ii).gt.z(count2(j), j)) then
                count2(j)  = ii-1
                exit
            endif
        enddo 
    endif
endif

if (flag3.eq.1) then
    count3(j) = countz(j)
else
    if (count3(j).gt.m) then
        count3(j) = countz(j)
    else
        do ii = 1, n+1, 1
            if (Zgrid(ii).gt.z(count3(j), 1)) then
                count3(j)  = ii-1
                exit
            endif
        enddo 
    endif
endif

call spline(z(:, j), wp(:, j), m, null, null,d2wpdt(:, j))
call spline(z(:, j), gamma_z1(:, j), m, null, null,d2gammadt1(:, j))
call spline(z(:, j), gamma_z2(:, j), m, null, null,d2gammadt2(:, j))
call spline(z(:, j), gamma_z3(:, j), m, null, null,d2gammadt3(:, j))
!call spline(z, d, m, null, null,d2ddt)

do i = 1, countz(j), 1

    call splint(z(:, j), wp(:,j), d2wpdt(:,j), m, Zgrid(i), wp_interp(i, j))
    call splint(z(:, j), wp(:,j), d2wpdt(:,j), m, Zgrid(i) + dz/2, Ai(i, j))
!    call splint(z, d, d2ddt, m, Zgrid(i), d_interp(i))
    call splint(z(:, j), gamma_z1(:, j), d2gammadt1(:, j), m, Zgrid(i), gamma_interp1(i, j))
  !  call splint(z(:, j), gamma_z1(:, j), d2gammadt1(:, j), m, Zgrid(i) + dz/2, Bi1(i, j))
    call splint(z(:, j), gamma_z2(:, j), d2gammadt2(:, j), m, Zgrid(i), gamma_interp2(i, j))
   ! call splint(z(:, j), gamma_z2(:, j), d2gammadt2(:, j), m, Zgrid(i) + dz/2, Bi2(i, j))
    call splint(z(:, j), gamma_z3(:, j), d2gammadt3(:, j), m, Zgrid(i), gamma_interp3(i, j))
   ! call splint(z(:, j), gamma_z3(:, j), d2gammadt3(:, j), m, Zgrid(i) + dz/2, Bi3(i, j))

    if (Zgrid(i).gt.z(m, j)) then
        exit
    endif
enddo
if (i.ne.(countz(j)+1)) then
    countz(j) = i 
endif
  
if (j.eq.1.or.j.eq.500.or.j.eq.1001) then
!    call write_arr(z1(:),mass1(:),count,'mass1(z)_',9,j)
!    call write_arr(z1(:),mass2(:),count,'mass2(z)_',9,j)
!    call write_arr(z1(:),mass3(:),count,'mass3(z)_',9,j)\
    call write_arr(Zgrid1(:),wp_interp(:, j),countz(j),'wp(z)_',6,j)
    !call write_arr(Zgrid(:),gamma_interp1(:),count,'g1(z)_',6,j)
    !call write_arr(Zgrid(:),gamma_interp2(:),count,'g2(z)_',6,j)
    !call write_arr(Zgrid(:),gamma_interp3(:),count,'g3(z)_',6,j)
endif
!do k = 2, countz(j)
!    dwp_interp(k, j) = (wp_interp(k, j) - wp_interp(k-1, j))/dz
!enddo
!    dwp_interp(1, j) = (wp_interp(2, j) - wp_interp(1, j))/dz
!
!call spline(Zgrid(:), dwp_interp(:, j), countz(j), null, null,d3wpdt(:, j))

enddo


deallocate(wp, mass1, mass2, mass3, d2wpdt, gamma_z1, gamma_z2, gamma_z3, z, d2gammadt1, d2gammadt2, d2gammadt3, d)
do i = 1, n+1
    Zgrid(i) = Z_measur+(i-1)*dz
enddo    
do i = 1, n+1
    Zgrid1(i) = (i-1)*dz
enddo   


Flux1 = 0 
Flux2 = 0 
Flux3 = 0 
!M0xCm = M0xCm0

if (const.eq.1) then
    epsilon1 = eps_max1
    epsilon2 = eps_max2
    epsilon3 = eps_max3
endif 


if (const.eq.2) then
    if ((ttime/86400).le.time1) then
        epsilon1 = eps_min1
        epsilon2 = eps_min2
        epsilon3 = eps_min3
    else if ((ttime/86400).le.time2) then
        epsilon1 = (eps_max1-eps_min1)*ttime/(time2-time1)/86400 + eps_min1 - time1*(eps_max1-eps_min1)/(time2-time1)
        epsilon2 = (eps_max2-eps_min2)*ttime/(time2-time1)/86400 + eps_min2 - time1*(eps_max2-eps_min2)/(time2-time1)
        epsilon3 = (eps_max3-eps_min3)*ttime/(time2-time1)/86400 + eps_min3 - time1*(eps_max3-eps_min3)/(time2-time1)
    else 
        epsilon1 = eps_max1
        epsilon2 = eps_max2
        epsilon3 = eps_max3
    endif
endif

if (const.eq.3) then
    time2 = time1+5
    time3 = time1+10
    if ((ttime/86400).le.time1) then
        epsilon1 = eps_max1
        epsilon2 = eps_max2
        epsilon3 = eps_max3
        
    else if ((ttime/86400).le.time2) then
        epsilon1 = (eps_min1-eps_max1)*ttime/(time2-time1)/86400 + eps_max1- time1*(eps_min1-eps_max1)/(time2-time1)
        epsilon2 = (eps_min2-eps_max2)*ttime/(time2-time1)/86400 + eps_max2- time1*(eps_min2-eps_max2)/(time2-time1)
        epsilon3 = (eps_min3-eps_max3)*ttime/(time3-time3)/86400 + eps_max3- time1*(eps_min3-eps_max3)/(time2-time1)
    else if  (((ttime/86400).gt.time2).and.((ttime/86400).le.time3))  then
        epsilon1 = (eps_max1-eps_min1)*ttime/(time3-time2)/86400 + eps_min1 - time2*(eps_max1-eps_min1)/(time3-time2)
        epsilon2 = (eps_max2-eps_min2)*ttime/(time3-time2)/86400 + eps_min2 - time2*(eps_max2-eps_min2)/(time3-time2)
        epsilon3 = (eps_max3-eps_min3)*ttime/(time3-time2)/86400 + eps_min3 - time2*(eps_max3-eps_min3)/(time3-time2)
    else
        epsilon1 = eps_max1
        epsilon2 = eps_max2
        epsilon3 = eps_max3
    endif
endif
Total_Sp = 0.
Total_Fd = 0.
Total_Sp1 = 0.
Total_Fd1 = 0.
Total_Sp2 = 0.
Total_Fd2 = 0.
Total_Sp3 = 0.
Total_Fd3 = 0.

   do j = 1, ni+1, 1
        Sp_cur1(1, j) =  dd0*(pi/6.)*ro1*p1*dp**(3.-sigma)*d0(j)**(sigma-epsilon1)
        Sp_cur2(1, j) = dd0*(pi/6.)*ro2*p2*dp**(3.-sigma)*d0(j)**(sigma-epsilon2)
        Sp_cur3(1, j) = dd0*(pi/6.)*ro3*p3*dp**(3.-sigma)*d0(j)**(sigma-epsilon3)
        !Sp_cur(1, j) = Sp_next1(1, j) !+  Sp_next2(1, j) + Sp_next3(1, j)
    enddo

      
     do j = 1, ni+1, 1
        if (j.eq.1.or.j.eq.ni+1) then
            Total_Sp1(1) = Total_Sp1(1) + Sp_cur1(1, j)
            Total_Fd1(1) = Total_Fd1(1) + Sp_cur1(1, j)*wp_interp(1, j)
            
            Total_Sp2(1) = Total_Sp2(1) + Sp_cur2(1, j)
            Total_Fd2(1) = Total_Fd2(1) + Sp_cur2(1, j)*wp_interp(1, j)
            
            Total_Sp3(1) = Total_Sp3(1) + Sp_cur3(1, j)
            Total_Fd3(1) = Total_Fd3(1) + Sp_cur3(1, j)*wp_interp(1, j)
        else 
            if (mod(j,2).eq.0) then
            Total_Sp1(1) = Total_Sp1(1) + 4*Sp_cur1(1, j)
            Total_Fd1(1) = Total_Fd1(1) + 4*Sp_cur1(1, j)*wp_interp(1, j)
            
            Total_Sp2(1) = Total_Sp2(1) + 4*Sp_cur2(1, j)
            Total_Fd2(1) = Total_Fd2(1) + 4*Sp_cur2(1, j)*wp_interp(1, j)
            
            Total_Sp3(1) = Total_Sp3(1) + 4*Sp_cur3(1, j)
            Total_Fd3(1) = Total_Fd3(1) + 4*Sp_cur3(1, j)*wp_interp(1, j)
            else
            Total_Sp1(1) = Total_Sp1(1) + 2*Sp_cur1(1, j)
            Total_Fd1(1) = Total_Fd1(1) + 2*Sp_cur1(1, j)*wp_interp(1, j)
            
            Total_Sp2(1) = Total_Sp2(1) + 2*Sp_cur2(1, j)
            Total_Fd2(1) = Total_Fd2(1) + 2*Sp_cur2(1, j)*wp_interp(1, j)
            
            Total_Sp3(1) = Total_Sp3(1) + 2*Sp_cur3(1, j)
            Total_Fd3(1) = Total_Fd3(1) + 2*Sp_cur3(1, j)*wp_interp(1, j)
            endif
        endif
     enddo
     
        Total_Sp1(1) = Total_Sp1(1)/3.
        Total_Sp2(1) = Total_Sp2(1)/3.
        Total_Sp3(1) = Total_Sp3(1)/3.
        
        Total_Fd1(1) = Total_Fd1(1)/3.
        Total_Fd2(1) = Total_Fd2(1)/3.
        Total_Fd3(1) = Total_Fd3(1)/3.
     
      


if (Sp_measur.ne.0.) then
            M0xCm1 = p1*Sp_measur/Total_Sp1(1)
            M0xCm2 = p2*Sp_measur/Total_Sp2(1)
            M0xCm3 = p3*Sp_measur/Total_Sp3(1)
        else 
            M0xCm1 = p1*Fd_measur/Total_Fd1(1)
            M0xCm2 = p2*Fd_measur/Total_Fd2(1)
            M0xCm3 = p3*Fd_measur/Total_Fd3(1)
        endif  
    
            Total_Sp1(1) = Total_Sp1(1)*M0xCm1
            Total_Sp2(1) = Total_Sp2(1)*M0xCm2
            Total_Sp3(1) = Total_Sp3(1)*M0xCm3
            Total_Fd1(1) = Total_Fd1(1)*M0xCm1
            Total_Fd2(1) = Total_Fd2(1)*M0xCm2
            Total_Fd3(1) = Total_Fd3(1)*M0xCm3

     Total_Sp(1) = Total_Sp1(1) + Total_Sp2(1) + Total_Sp3(1)
     Total_Fd(1) = Total_Fd1(1) + Total_Fd2(1) + Total_Fd3(1)
do j= 1, ni+1, 1 
    Sp_cur1(1, j) = Sp_cur1(1, j)*M0xCm1
    Sp_cur2(1, j) = Sp_cur2(1, j)*M0xCm2
    Sp_cur3(1, j) = Sp_cur3(1, j)*M0xCm3
        !Sp_cur(1, j) = Sp_cur1(1, j) !+  Sp_cur2(1, j) + Sp_next3(1, j)
        enddo   
do i = 1, n+1, 1
    Sp_norm(i) = Total_Sp(i)/Total_Sp(1)
    Fd_norm(i) = Total_Fd(i)/Total_Fd(1)
enddo   
Flux1 = Total_Fd1(1)
Flux2 = Total_Fd2(1) 
Flux3 = Total_Fd3(1)  

print *, int(ttime/86400)
call write_arr(Zgrid1(:),Total_Sp(:),n+1,'Sp(z)_',6,int(ttime/86400))
call write_arr(Zgrid1(:),Total_Fd(:),n+1,'Fd(z)_',6,int(ttime/86400))
call write_arr(Zgrid1(:),Sp_norm(:),n+1,'Sp(z)_norm_',11,int(ttime/86400))
call write_arr(Zgrid1(:),Fd_norm(:),n+1,'Fd(z)_norm_',11,int(ttime/86400))

dt2 = dtime**2
dz2 = 2.*dz
dz22 = 2.*dz**2
do  it = 2, ntime, 1
    ttime = (it-1)*dtime
        
    Total_Sp = 0.
    Total_Fd = 0.
Total_Sp1 = 0.
Total_Fd1 = 0.
Total_Sp2 = 0.
Total_Fd2 = 0.
Total_Sp3 = 0.
Total_Fd3 = 0.

!    if (const.eq.0) then
!        dtsave = dtsave1
!        epsilon1 = eps_min1 + (eps_max1-eps_min1)*sin(ttime/(2*3.14159265358979323846*86400*30)) !3.5 + 1*sin(ttime/(2*3.14159265358979323846*86400*30))
!        epsilon2 = eps_min2 + (eps_max2-eps_min2)*sin(ttime/(2*3.14159265358979323846*86400*30)) !3.5 + 1*sin(ttime/(2*3.14159265358979323846*86400*30))
!        epsilon3 = eps_min3 + (eps_max3-eps_min3)*sin(ttime/(2*3.14159265358979323846*86400*30)) !3.5 + 1*sin(ttime/(2*3.14159265358979323846*86400*30))
!    endif    
!    
!    if (const.eq.2) then
!        if ((ttime/86400).le.time1) then
!            dtsave = dtsave1
!            epsilon1 = eps_min1
!            epsilon2 = eps_min2
!            epsilon3 = eps_min3
!        else if ((ttime/86400).le.time2) then
!            dtsave = dtsave1
!            epsilon1 = (eps_max1-eps_min1)*ttime/(time2-time1)/86400 + eps_min1 - time1*(eps_max1-eps_min1)/(time2-time1)
!            epsilon2 = (eps_max2-eps_min2)*ttime/(time2-time1)/86400 + eps_min2 - time1*(eps_max2-eps_min2)/(time2-time1)
!            epsilon3 = (eps_max3-eps_min3)*ttime/(time2-time1)/86400 + eps_min3 - time1*(eps_max3-eps_min3)/(time2-time1)
!        else 
!            dtsave = dtsave2
!            epsilon1 = eps_max1
!            epsilon2 = eps_max2
!            epsilon3 = eps_max3
!        endif
!    endif
!    
!    if (const.eq.3) then
!        time2 = time1+5
!        time3 = time1+10
!        if ((ttime/86400).le.time1) then
!            dtsave = dtsave1
!            epsilon1 = eps_max1
!            epsilon2 = eps_max2
!            epsilon3 = eps_max3
!            
!        else if ((ttime/86400).le.time2) then
!            dtsave = dtsave1
!            epsilon1 = (eps_min1-eps_max1)*ttime/(time2-time1)/86400 + eps_max1 - time1*(eps_min1-eps_max1)/(time2-time1)
!            epsilon2 = (eps_min2-eps_max2)*ttime/(time2-time1)/86400 + eps_max2 - time1*(eps_min2-eps_max2)/(time2-time1)
!            epsilon3 = (eps_min3-eps_max3)*ttime/(time2-time1)/86400 + eps_max3 - time1*(eps_min3-eps_max3)/(time2-time1)
!        else if  (((ttime/86400).gt.time2).and.((ttime/86400).le.time3))  then
!            dtsave = dtsave1
!            epsilon1 = (eps_max1-eps_min1)*ttime/(time3-time2)/86400 + eps_min1 - time2*(eps_max1-eps_min1)/(time3-time2)
!            epsilon2 = (eps_max2-eps_min2)*ttime/(time3-time2)/86400 + eps_min2 - time2*(eps_max2-eps_min2)/(time3-time2)
!            epsilon3 = (eps_max3-eps_min3)*ttime/(time3-time2)/86400 + eps_min3 - time2*(eps_max3-eps_min3)/(time3-time2)
!        else
!            dtsave = dtsave2
!            epsilon1 = eps_max1
!            epsilon2 = eps_max2
!            epsilon3 = eps_max3
!        endif
!    endif
        
    
!     if ((ttime/86400).le.time1) then
!            M0xCm = M0xCm0
!        else if ((ttime/86400).le.time2) then
!            M0xCm = (2*M0xCm0-M0xCm0)*ttime/(time2-time1)/86400 + M0xCm0 - time1*(2*M0xCm0-M0xCm0)/(time2-time1)
!        else 
!            M0xCm  = 2*M0xCm0 
!        endif

!    write(2028,*) ttime/86400, epsilon 
!       
!        a4 = (ttime-t_max)
!        a3 = exp(-(ttime-t_max)**2/2/sigma_eps**2)
!        epsilon = (eps_max-eps_min)*exp(-(ttime-t_max)**2/2/sigma_eps**2)+eps_min 
    do j = 1, ni+1, 1
!        
!        if (it.eq.1) then
!            epsilon = (eps_max-eps_min)*exp(-(0.-t_max)**2/2/sigma_eps**2)+eps_min 
!            Sp_cur(1, j) = d0(j)**(sigma-epsilon)
!        endif
        Sp_next1(1, j) = M0xCm1*dd0*(pi/6.)*ro1*p1*dp**(3.-sigma)*d0(j)**(sigma-epsilon1)
        Sp_next2(1, j) = M0xCm2*dd0*(pi/6.)*ro2*p2*dp**(3.-sigma)*d0(j)**(sigma-epsilon2)
        Sp_next3(1, j) = M0xCm3*dd0*(pi/6.)*ro3*p3*dp**(3.-sigma)*d0(j)**(sigma-epsilon3)
        !Sp_next(1, j) = Sp_next1(1, j) !+  Sp_next2(1, j) + Sp_next3(1, j)
        !Sp_next(1, j) = M0xCm*d0(j)**(sigma-epsilon)*dd0
    wp11 = wp_interp(1, j)
        if (j.eq.1.or.j.eq.ni+1) then
            Total_Sp1(1) = Total_Sp1(1) + Sp_next1(1, j)
            Total_Sp2(1) = Total_Sp2(1) + Sp_next2(1, j)
            Total_Sp3(1) = Total_Sp3(1) + Sp_next3(1, j)
            
            Total_Fd1(1) = Total_Fd1(1) + Sp_next1(1, j)*wp11
            Total_Fd2(1) = Total_Fd2(1) + Sp_next2(1, j)*wp11
            Total_Fd3(1) = Total_Fd3(1) + Sp_next3(1, j)*wp11
        else 
            if (mod(j,2).eq.0) then
                Total_Sp1(1) = Total_Sp1(1) + 4*Sp_next1(1, j)
                Total_Sp2(1) = Total_Sp2(1) + 4*Sp_next2(1, j)
                Total_Sp3(1) = Total_Sp3(1) + 4*Sp_next3(1, j)
                
                Total_Fd1(1) = Total_Fd1(1) + 4*Sp_next1(1, j)*wp11
                Total_Fd2(1) = Total_Fd2(1) + 4*Sp_next2(1, j)*wp11
                Total_Fd3(1) = Total_Fd3(1) + 4*Sp_next3(1, j)*wp11
            else
                Total_Sp1(1) = Total_Sp1(1) + 2*Sp_next1(1, j)
                Total_Sp2(1) = Total_Sp2(1) + 2*Sp_next2(1, j)
                Total_Sp3(1) = Total_Sp3(1) + 2*Sp_next3(1, j)
                
                Total_Fd1(1) = Total_Fd1(1) + 2*Sp_next1(1, j)*wp11
                Total_Fd2(1) = Total_Fd2(1) + 2*Sp_next2(1, j)*wp11
                Total_Fd3(1) = Total_Fd3(1) + 2*Sp_next3(1, j)*wp11
            endif
        endif
        countzj = countz(j)
        count1j = count1(j)
        count2j = count2(j)
        count3j = count3(j)
        
        do i = 2, countzj-1, 1
            wpi = wp_interp(i, j)
            wpi1 = wp_interp(i-1, j)
            wpi2 = wp_interp(i+1, j)
            Aij = Ai(i, j)
            Aij1 = Ai(i-1, j)
           ! Aij2 = Ai(i+1, j)
            
            Sp_cur1ij = Sp_cur1(i, j)
            Sp_cur2ij = Sp_cur2(i, j)
            Sp_cur3ij = Sp_cur3(i, j)
            
            Sp_cur1ij1 = Sp_cur1(i-1, j)
            Sp_cur2ij1 = Sp_cur2(i-1, j)
            Sp_cur3ij1 = Sp_cur3(i-1, j)
            
            Sp_cur1ij2 = Sp_cur1(i+1, j)
            Sp_cur2ij2 = Sp_cur2(i+1, j)
            Sp_cur3ij2 = Sp_cur3(i+1, j)
!!            
            Aijwpi2 = Aij*wpi2
            Aijwpi = Aij*wpi
            Aij1wpi = Aij1*wpi
            Aij1wpi1=Aij1*wpi1
!            A1 = (wp_interp(i, j)+wp_interp(i-1, j))/2
!            A2 = (wp_interp(i, j)+wp_interp(i+1, j))/2
        
            if (i.le.count1j) then
                
!            Spn = Sp_cur1(i, j) - dtime*(wp_interp(i+1, j)*Sp_cur1(i+1, j)-wp_interp(i-1, j)*Sp_cur1(i-1,j))/dz2
!            Spn = Spn + dt2*(Ai(i, j)*(wp_interp(i+1, j)*Sp_cur1(i+1, j)-wp_interp(i, j)*Sp_cur1(i, j))-Ai(i-1, j)*(wp_interp(i, j)*Sp_cur1(i, j)-wp_interp(i-1,j)*Sp_cur1(i-1,j)))/dz22
!            Spn = Spn - dtime*gamma_interp1(i, j)*Sp_cur1(i, j) 
!            Sp_next1(i, j) = Spn 
            
            
            Spn = Sp_cur1ij - dtime*(wpi2*Sp_cur1ij2-wpi1*Sp_cur1ij1)/dz2
            Spn = Spn + dt2*((Aijwpi2*Sp_cur1ij2-Aijwpi*Sp_cur1ij)-(Aij1wpi*Sp_cur1ij-Aij1wpi1*Sp_cur1ij1))/dz22
            Spn = Spn - dtime*gamma_interp1(i, j)*Sp_cur1ij
            Sp_next1(i, j) = Spn 
!                Spn = Sp_cur1ij - dtime*(wpi2*Sp_cur1ij1-wpi1*Sp_cur1ij1)/dz2
!                Spn = Spn + dt2*((Aijwpi2*Sp_cur1ij1-Aijwpi*Sp_cur1ij)-(Aij1wpi*Sp_cur1ij-Aij1wpi1*Sp_cur1ij1))/dz22
!                Spn = Spn - dtime*gamma_interp1(i, j)*Sp_cur1ij
!                Sp_next1(i, j) = Spn 
!            else
!                Sp_next1(i, j) = Sp_cur1ij
            endif
                 
            if (i.le.count2j) then
                Spn = Sp_cur2ij - dtime*(wpi2*Sp_cur2ij2-wpi1*Sp_cur2ij1)/dz2
                Spn = Spn + dt2*((Aijwpi2*Sp_cur2ij2-Aijwpi*Sp_cur2ij)-(Aij1wpi*Sp_cur2ij-Aij1wpi1*Sp_cur2ij1))/dz22
                Spn = Spn - dtime*gamma_interp2(i, j)*Sp_cur2ij
                Sp_next2(i, j) = Spn 
            
!            else
!                Sp_next2(i, j) = Sp_cur2ij
            endif
            if (i.le.count3j) then
                Spn = Sp_cur3ij - dtime*(wpi2*Sp_cur3ij2-wpi1*Sp_cur3ij1)/dz2
                Spn = Spn + dt2*((Aijwpi2*Sp_cur3ij2-Aijwpi*Sp_cur3ij)-(Aij1wpi*Sp_cur3ij-Aij1wpi1*Sp_cur3ij1))/dz22
                Spn = Spn - dtime*gamma_interp3(i, j)*Sp_cur3ij
                Sp_next3(i, j) = Spn 
           
!            else
!                Sp_next3(i, j) = Sp_cur3ij
            
            endif
            
            
            
!            Source_term1 = (1 - gamma_interp(i, j)*dtime + dwpi*gamma_interp(i, j)*(dtime**2)/2 + ((gamma_interp(i, j)*dtime)**2)/2)*Sp_cur(i, j)
!            Source_term2 = (-dtime + dwpi*(dtime**2)/2 + gamma_interp(i, j)*(dtime**2)/2)
!            Source_term2 = Source_term2*((wpi2*Sp_cur(i+1, j)-wpi1*Sp_cur(i-1,j))/2/dz - dtime*(Ai(i, j)*(wpi2*Sp_cur(i+1, j)-wpi*Sp_cur(i, j))-Ai(i-1, j)*(wpi*Sp_cur(i, j)-wpi1*Sp_cur(i-1,j)))/2/dz**2)
!            Source_term3 = (dtime**2)*wpi*(wpi2*Sp_cur(i+1, j) - 2*wpi*Sp_cur(i, j) + wpi1*Sp_cur(i-1, j))/2/dz**2
!            Source_term3 = Source_term3 + (dtime**2)*wpi*((gamma_interp(i+1, j)*Sp_cur(i+1, j)-gamma_interp(i-1, j)*Sp_cur(i-1,j))/2/dz - dtime*(Bi(i, j)*(gamma_interp(i+1, j)*Sp_cur(i+1, j)-gamma_interp(i, j)*Sp_cur(i, j))-Bi(i-1, j)*(gamma_interp(i, j)*Sp_cur(i, j)-gamma_interp(i-1,j)*Sp_cur(i-1,j)))/2/dz**2)/2
!            
!            Sp_next(i, j) = Sp_next(i, j) - dtime*gamma_interp(i, j)*(Source_term1 + Source_term2 + Source_term3)
           
            
         !   Sp_next(i, j) = Sp_next1(i, j) !+ Sp_next2(i, j) + Sp_next3(i, j)

!            Sp_next(i, j) = Sp_next(i, j) + (dtime**2)*gamma_interp(i, j)*(wpi2*Sp_cur(i+1, j)-wpi1*Sp_cur(i-1,j))/2/dz
!            Sp_next(i, j) = Sp_next(i, j) - (dtime**3)*gamma_interp(i, j)*(Ai(i, j)*(wpi2*Sp_cur(i+1, j)-wpi*Sp_cur(i, j))-Ai(i-1, j)*(wpi*Sp_cur(i, j)-wpi1*Sp_cur(i-1,j))/2/dz**2)
!            Sp_next(i, j) = Sp_next(i, j) + ((dtime*gamma_interp(i, j))**2)*Sp_cur(i, j)
!            
        
            if (mod(ttime, dtsave).eq.0) then 
                if (j.eq.1.or.j.eq.ni+1) then
                        Total_Sp1(i) = Total_Sp1(i) + Sp_next1(i, j)
                        Total_Sp2(i) = Total_Sp2(i) + Sp_next2(i, j)
                        Total_Sp3(i) = Total_Sp3(i) + Sp_next3(i, j)
                        
                        Total_Fd1(i) = Total_Fd1(i) + Sp_next1(i, j)*wpi
                        Total_Fd2(i) = Total_Fd2(i) + Sp_next2(i, j)*wpi
                        Total_Fd3(i) = Total_Fd3(i) + Sp_next3(i, j)*wpi
                else 
                    if (mod(j,2).eq.0) then
                        Total_Sp1(i) = Total_Sp1(i) + 4*Sp_next1(i, j)
                        Total_Sp2(i) = Total_Sp2(i) + 4*Sp_next2(i, j)
                        Total_Sp3(i) = Total_Sp3(i) + 4*Sp_next3(i, j)
                        
                        Total_Fd1(i) = Total_Fd1(i) + 4*Sp_next1(i, j)*wpi
                        Total_Fd2(i) = Total_Fd2(i) + 4*Sp_next2(i, j)*wpi
                        Total_Fd3(i) = Total_Fd3(i) + 4*Sp_next3(i, j)*wpi
                    else
                        Total_Sp1(i) = Total_Sp1(i) + 2*Sp_next1(i, j)
                        Total_Sp2(i) = Total_Sp2(i) + 2*Sp_next2(i, j)
                        Total_Sp3(i) = Total_Sp3(i) + 2*Sp_next3(i, j)
                        
                        Total_Fd1(i) = Total_Fd1(i) + 2*Sp_next1(i, j)*wpi
                        Total_Fd2(i) = Total_Fd2(i) + 2*Sp_next2(i, j)*wpi
                        Total_Fd3(i) = Total_Fd3(i) + 2*Sp_next3(i, j)*wpi
                    endif 
                endif
            endif
        enddo
        
        wpn = wp_interp(countzj, j)
        wpn1 = wp_interp(countzj-1, j)
        if (countzj.le.count1j) then
            Spn = Sp_cur1(countzj, j) - dtime*(wpn*Sp_cur1(countzj, j)-wpn1*Sp_cur1(countzj-1, j))/dz 
            Spn = Spn - dtime*gamma_interp1(countzj, j)*Sp_cur1(countzj, j)
            Sp_next1(countzj, j) = Spn
!        else
!            Sp_next1(countzj, j)=Sp_cur1(countzj, j)
        endif
        
        if (countzj.le.count2j) then
            Spn = Sp_cur2(countzj, j) - dtime*(wpn*Sp_cur2(countzj, j)-wpn1*Sp_cur2(countzj-1, j))/dz
            Spn = Spn - dtime*gamma_interp2(countzj, j)*Sp_cur2(countzj, j)
            Sp_next2(countzj, j) = Spn
!        else
!            Sp_next2(countzj, j)=Sp_cur2(countzj, j)
        endif
        
        if (countzj.le.count3j) then
           Spn = Sp_cur3(countzj, j) - dtime*(wpn*Sp_cur3(countzj, j)-wpn1*Sp_cur3(countzj-1, j))/dz
           Spn = Spn - dtime*gamma_interp3(countzj, j)*Sp_cur3(countzj, j) 
           Sp_next3(countzj, j) = Spn
!        else
!            Sp_next3(countzj, j)=Sp_cur3(countzj, j)
        endif
        
         !Sp_next(countzj, j) = Sp_next1(countzj, j) !+ Sp_next2(countzj, j) + Sp_next3(countzj, j)
         
!        Source_term1 = (1 - gamma_interp(countzj, j)*dtime + dwpn*gamma_interp(countzj, j)*(dtime**2)/2 + ((gamma_interp(countzj, j)*dtime)**2)/2)*Sp_cur(countzj, j)
!        Source_term2 = (-dtime + dwpn*(dtime**2)/2 + gamma_interp(countzj, j)*(dtime**2)/2)
!        Source_term2 = Source_term2*((wpn*Sp_cur(countzj, j)-wpn1*Sp_cur(countzj-1,j))/dz)
!        Source_term3 = (dtime**2)*wpn*(2*wpn*Sp_cur(countzj, j) - 5*wpn1*Sp_cur(countzj-1, j) + 4*wp_interp(countzj-2, j)*Sp_cur(countzj-2, j)- wp_interp(countzj-3, j)*Sp_cur(countzj-3, j))/2/dz**2
!        Source_term3 = Source_term3 + (dtime**2)*wpn*((gamma_interp(countzj, j)*Sp_cur(countzj, j)-gamma_interp(countzj-1, j)*Sp_cur(countzj-1,j))/dz)/2
!       
!        Sp_next(countzj, j) = Sp_next(countzj, j) - dtime*gamma_interp(countzj, j)*(Source_term1 + Source_term2 + Source_term3)
          
!        Sp_next(countzj, j) = Sp_next(countzj, j) + (dtime**2)*gamma_interp(i, j)*wpn*(Sp_cur(countzj, j)-Sp_cur(countzj-1, j))/dz 
!        Sp_next(countzj, j) = Sp_next(countzj, j) + ((dtime*gamma_interp(countzj, j))**2)*Sp_cur(countzj, j)
            
        
        if (mod(ttime, dtsave).eq.0) then 
            if (j.eq.1.or.j.eq.ni+1) then
                    Total_Sp1(countzj) = Total_Sp1(countzj) + Sp_next1(countzj, j)
                    Total_Sp2(countzj) = Total_Sp2(countzj) + Sp_next2(countzj, j)
                    Total_Sp3(countzj) = Total_Sp3(countzj) + Sp_next3(countzj, j)
                    
                    Total_Fd1(countzj) = Total_Fd1(countzj) + Sp_next1(countzj, j)*wpn
                    Total_Fd2(countzj) = Total_Fd2(countzj) + Sp_next2(countzj, j)*wpn
                    Total_Fd3(countzj) = Total_Fd3(countzj) + Sp_next3(countzj, j)*wpn
            else 
                if (mod(j,2).eq.0) then
                    Total_Sp1(countzj) = Total_Sp1(countzj) + 4*Sp_next1(countzj, j)
                    Total_Sp2(countzj) = Total_Sp2(countzj) + 4*Sp_next2(countzj, j)
                    Total_Sp3(countzj) = Total_Sp3(countzj) + 4*Sp_next3(countzj, j)
                    
                    Total_Fd1(countzj) = Total_Fd1(countzj) + 4*Sp_next1(countzj, j)*wpn
                    Total_Fd2(countzj) = Total_Fd2(countzj) + 4*Sp_next2(countzj, j)*wpn
                    Total_Fd3(countzj) = Total_Fd3(countzj) + 4*Sp_next3(countzj, j)*wpn
                else
                    Total_Sp1(countzj) = Total_Sp1(countzj) + 2*Sp_next1(countzj, j)
                    Total_Sp2(countzj) = Total_Sp2(countzj) + 2*Sp_next2(countzj, j)
                    Total_Sp3(countzj) = Total_Sp3(countzj) + 2*Sp_next3(countzj, j)
                    
                    Total_Fd1(countzj) = Total_Fd1(countzj) + 2*Sp_next1(countzj, j)*wpn
                    Total_Fd2(countzj) = Total_Fd2(countzj) + 2*Sp_next2(countzj, j)*wpn
                    Total_Fd3(countzj) = Total_Fd3(countzj) + 2*Sp_next3(countzj, j)*wpn
                endif 
            endif     
        endif 
    enddo  
    
    Sp_cur1 = Sp_next1
    Sp_cur2 = Sp_next2
    Sp_cur3 = Sp_next3
   ! Sp_cur = Sp_next
    if (mod(ttime, dtsave).eq.0) then  
        do i = 1, n+1, 1  
            Total_Sp1(i) = Total_Sp1(i)/3.
            Total_Sp2(i) = Total_Sp2(i)/3.
            Total_Sp3(i) = Total_Sp3(i)/3.
            
            Total_Fd1(i) = Total_Fd1(i)/3.
            Total_Fd2(i) = Total_Fd2(i)/3.
            Total_Fd3(i) = Total_Fd3(i)/3.
        enddo
    else
        Total_Sp1(1) = Total_Sp1(1)/3.
        Total_Sp2(1) = Total_Sp2(1)/3.
        Total_Sp3(1) = Total_Sp3(1)/3.
        
        Total_Fd1(1) = Total_Fd1(1)/3.
        Total_Fd2(1) = Total_Fd2(1)/3.
        Total_Fd3(1) = Total_Fd3(1)/3.
    endif 
    
  

        dM0xCm1 = Flux1/Total_Fd1(1)
        M0xCm1 = M0xCm1*dM0xCm1
        
        dM0xCm2 = Flux2/Total_Fd2(1)
        M0xCm2 = M0xCm2*dM0xCm2
        
        dM0xCm3 = Flux3/Total_Fd3(1)
        M0xCm3 = M0xCm3*dM0xCm3
        if (mod(ttime, dtsave).eq.0) then 
            do i = 1, n+1, 1  
                Total_Sp1(i) = Total_Sp1(i)*dM0xCm1
                Total_Sp2(i) = Total_Sp2(i)*dM0xCm2
                Total_Sp3(i) = Total_Sp3(i)*dM0xCm3
                
                Total_Fd1(i) = Total_Fd1(i)*dM0xCm1
                Total_Fd2(i) = Total_Fd2(i)*dM0xCm2
                Total_Fd3(i) = Total_Fd3(i)*dM0xCm3
            enddo        
            do i = 1, n+1, 1  
                Total_Sp(i) = Total_Sp1(i) +Total_Sp2(i)+Total_Sp3(i)
                Total_Fd(i) = Total_Fd1(i) +Total_Fd2(i)+Total_Fd3(i)
            enddo

        endif

    

    
    if (mod(ttime, dtsave).eq.0) then 
    do i = 1, n+1, 1
        Sp_norm(i) = Total_Sp(i)/Total_Sp(1)
        Fd_norm(i) = Total_Fd(i)/Total_Fd(1)
    enddo   
    endif
    
      
    
    if (mod(ttime, dtsave).eq.0) then 
        print *, int(ttime/86400)
            call write_arr(Zgrid1(:),Total_Sp(:),n+1,'Sp(z)_',6,int(ttime/86400))
            call write_arr(Zgrid1(:),Total_Fd(:),n+1,'Fd(z)_',6,int(ttime/86400))
            call write_arr(Zgrid1(:),Sp_norm(:),n+1,'Sp(z)_norm_',11,int(ttime/86400))
            call write_arr(Zgrid1(:),Fd_norm(:),n+1,'Fd(z)_norm_',11,int(ttime/86400))
        endif

    enddo
    
    close(2028)
    deallocate(Zgrid, gamma_interp1, gamma_interp2, gamma_interp3, wp_interp, Total_Sp, Total_Fd)
    deallocate( O2_conc)
    deallocate(T)
    deallocate(d2Tdt)
    deallocate(O2_data) 
    deallocate(d2O2dt)
    !deallocate(d2wpdt)
    !deallocate(d2gammadt1, d2gammadt2, d2gammadt3)
    deallocate(T_data)   
    !deallocate(d)
    deallocate(Sp_norm, Fd_norm, Z_data1, Z_data2)    
    deallocate(d0, Ai)
    !deallocate(d3wpdt, dwp_interp) 
    

    end program Unsteady_Eulag_aggregates


    subroutine gamma_func(a, b, Cr, Tref, Q10, K_O2,  time, T, O2_conc, gamma_z)
        real (kind = 4):: time, gamma_z, T, O2_conc
        real (kind = 4):: a, b, Cr, Tref, Q10, Cw, K_O2, sigma, eta
        integer n_data1,n_data2, vartime
        common /cm1/ Cw, sigma, eta, n_data1, n_data2, vartime
        
        if (vartime.eq.0) then
            gamma_z = Cr
        else
            gamma_z = b/(a + time)
        endif
        
        gamma_z = gamma_z * (Q10**((T-Tref)/10.))
        if ((O2_conc.eq.0.).or.(K_O2.eq.0.)) then
            gamma_z = gamma_z
        else
            gamma_z = gamma_z * O2_conc/(K_O2 + O2_conc)
        endif

    end subroutine
    
    subroutine spline(x,y,n,yp1,ypn,y2)
    
        integer n,NMAX
        real(kind = 4)::x(n), yp1,ypn,y(n),y2(n)
        integer i,k
        real(kind = 4):: p,qn,sig,un,u(n)
       
        if (yp1.gt..99e30) then 
            y2(1)=0.
            u(1)=0.
        else 
            y2(1)=-0.5
            u(1)=(3./(x(2)-x(1)))*((y(2)-y(1))/(x(2)-x(1))-yp1)
        endif
        
        do i=2,n-1 
            sig=(x(i)-x(i-1))/(x(i+1)-x(i-1))
            p=sig*y2(i-1)+2.
            y2(i)=(sig-1.)/p
            u(i)=(6.*((y(i+1)-y(i))/(x(i+1)-x(i))-(y(i)-y(i-1))/(x(i)-x(i-1)))/(x(i+1)-x(i-1))-sig*u(i-1))/p
        enddo 
    
        
        if (ypn.gt..99e30) then
            qn=0.
            un=0.
        else 
            qn=0.5
            un=(3./(x(n)-x(n-1)))*(ypn-(y(n)-y(n-1))/(x(n)-x(n-1)))
        endif
        
        y2(n)=(un-qn*u(n-1))/(qn*y2(n-1)+1.)
        do k=n-1,1,-1 
            y2(k)=y2(k)*y2(k+1)+u(k)
        enddo 
    end

   SUBROUTINE splint(xa,ya,y2a,n,x,y)
    INTEGER n
    REAL(kind = 4):: x,y,xa(n),y2a(n),ya(n)
    INTEGER k,khi,klo
    REAL(kind = 4)::  a,b,h
    klo=1 
    khi=n
    1 if (khi-klo.gt.1)then
    k=(khi+klo)/2
    if(xa(k).gt.x)then
    khi=k
    else
    klo=k
    endif
    goto 1
    endif 
    h=xa(khi)-xa(klo)
    if (h.eq.0.) pause 
    a=(xa(khi)-x)/h 
    b=(x-xa(klo))/h
    y=a*ya(klo)+b*ya(khi)+((a**3-a)*y2a(klo)+(b**3-b)*y2a(khi))*(h**2)/6.

    return
    END
   
       
    subroutine write_arr(arr1,arr2,N,fname1,len,tlev)
    implicit none
    ! writes arr1 and arr2 as columns in file
    integer N,tlev,len
    real(kind = 4) arr1(N)
    real(kind = 4) arr2(N)
    character(len) fname1
    integer len1,curlen,i
    character*1000 fname
    character*10 str1,tstr
    
    str1= ''
    tstr = ''
    fname = ''
    len1=len_trim(fname1)
    fname(1:len1)=fname1(1:len1)
    curlen=len1
    write(str1,'(I10)')tlev
    tstr=ADJUSTL(str1)
    len1=len_trim(tstr)
    fname(curlen+1:curlen+len1)=tstr(1:len1)
    curlen=curlen+len1
    fname(curlen+1:curlen+4)='.dat'

    OPEN(2024,FILE=fname)
    do i=1,N
    write(2024,*)arr1(i),arr2(i)
    end do
    CLOSE(2024)
    end subroutine


   subroutine analytical_solution(n, ni, M0xCm, dd0, Zgrid, d0, Fd_cur,  Sp_cur, Total_Sp, Total_Fd)
    integer:: n, ni, i, j, vartime,  n_data1, n_data2
    real (kind = 4):: Zgrid(n+1), d0(ni+1), Fd_cur(n+1, ni+1),  Sp_cur(n+1, ni+1), Total_Sp(n+1), Total_Fd(n+1)
    real (kind = 4):: a123,  M0xCm, dd0, fi
    real (kind = 4):: a, b, Cr, Tref, Q10, Cw, K_O2, sigma, eta
    common /cm1/a, b, Cr, Tref, Q10, Cw, K_O2, sigma, eta, n_data1, n_data2, vartime
        
   
    if (vartime.eq.0) then
        do i=1, n+1, 1
            Sp_cur(i, 1) = 0
            Total_Sp(i) = 0
                a123 = (sigma*Cw*(d0(1)**eta)/eta/Cr)
                if (Zgrid(i).lt.a123) then
                    Sp_cur(i, 1) =  M0xCm*dd0*(d0(1)**(sigma-epsilon))*(1-(eta*Cr*(Zgrid(i)))/sigma/Cw/(d0(1)**eta))**((sigma-eta)/eta) 
                    Total_Sp(1) = Sp_cur(i, 1)
                endif
                do j=2, ni, 1
                    a123 = (sigma*Cw*(d0(j)**eta)/eta/Cr)
                    if (Zgrid(i).lt.a123) then
                    Sp_cur(i, j) =  M0xCm*dd0*(d0(j)**(sigma-epsilon))*(1-(eta*Cr*Zgrid(i))/sigma/Cw/(d0(j)**eta))**((sigma-eta)/eta)
                    if (mod(j,2).eq.0) then
                        Total_Sp(i) = Total_Sp(i) + 4*Sp_cur(i, j)
                    else
                        Total_Sp(i) = Total_Sp(i) + 2*Sp_cur(i, j)
                    endif    
                    endif
                enddo
                a123 = (sigma*Cw*(d0(ni+1)**eta)/eta/Cr)
                if (Zgrid(i).lt.a123) then
                    Sp_cur(i, ni+1) =  M0xCm*dd0*(d0(ni+1)**(sigma-epsilon))*(1-(eta*Cr*Zgrid(i))/sigma/Cw/(d0(ni+1)**eta))**((sigma-eta)/eta)
                    Total_Sp(i) = Total_Sp(i) + Sp_cur(i, ni+1)
                endif
           Total_Sp(i) =  Total_Sp(i)/3
        enddo


        do i=1, n+1, 1
            Fd_cur(i,1) = 0
            Total_Fd(i) = 0
                a123 = (sigma*Cw*(d0(1)**eta)/eta/Cr)
                if (Zgrid(i).lt.a123) then
                    Fd_cur(i,1) = M0xCm * Cw * dd0*((d0(1)**(eta+sigma-epsilon))*(1-(eta*Cr*Zgrid(i))/sigma/Cw/(d0(1)**eta))**(sigma/eta))
                    Total_Fd(i) =Fd_cur(i,1)
                endif
                do j=2, ni, 1
                    a123 = (sigma*Cw*(d0(j)**eta)/eta/Cr)
                    if (Zgrid(i).lt.a123) then
                    Fd_cur(i,j) = M0xCm * Cw * dd0*(d0(j)**(eta+sigma-epsilon))*(1-(eta*Cr*Zgrid(i))/sigma/Cw/(d0(j)**eta))**(sigma/eta)
                    if (mod(j,2).eq.0) then
                        Total_Fd(i) = Total_Fd(i) + 4*Fd_cur(i,j)
                    else
                        Total_Fd(i) = Total_Fd(i) + 2*Fd_cur(i,j)
                    endif    
                    endif
                enddo
                a123 = (sigma*Cw*(d0(ni+1)**eta)/eta/Cr)
                if (Zgrid(i).lt.a123) then
                    Fd_cur(i,ni+1) =  M0xCm * Cw * dd0*(d0(ni+1)**(eta+sigma-epsilon))*(1-(eta*Cr*Zgrid(i))/sigma/Cw/(d0(ni+1)**eta))**(sigma/eta)
                    Total_Fd(i) =Total_Fd(i) + Fd_cur(i,ni+1)
                endif
             Total_Fd(i) =  Total_Fd(i)/3
                
        enddo
    
    
    else
    
    do i=1, n+1, 1
            Sp_cur(i, 1) = 0
            Total_Sp(i) = 0
            
            fi = (1-eta*b/sigma)/a/Cw/(d0(1)**eta)
            Sp_cur(i, j) = M0xCm * dd0 * (d0(1)**(sigma-epsilon))*(1+fi*Zgrid(i))**((eta-sigma)*b/(sigma-eta*b))
            Total_Sp(i) = Sp_cur(i, 1)
            do j=2, ni, 1
                fi = (1-eta*b/sigma)/a/Cw/(d0(j)**eta)
                Sp_cur(i, j) = M0xCm * dd0 * (d0(j)**(sigma-epsilon))*(1+fi*Zgrid(i))**((eta-sigma)*b/(sigma-eta*b))
                if (mod(j,2).eq.0) then
                    Total_Sp(i) = Total_Sp(i) + 4*Sp_cur(i, j)
                else
                    Total_Sp(i) = Total_Sp(i) + 2*Sp_cur(i, j)
                endif 
            enddo
            fi = (1-eta*b/sigma)/a/Cw/(d0(ni+1)**eta)
            Sp_cur(i, ni+1) = M0xCm * dd0 * (d0(ni+1)**(sigma-epsilon))*(1+fi*Zgrid(i))**((eta-sigma)*b/(sigma-eta*b))
            Total_Sp(i) = Total_Sp(i) + Sp_cur(i, ni+1) 
            Total_Sp(i) = Total_Sp(i)/3
    enddo


    
    do i=1, n+1, 1
            Fd_cur(i,1) = 0
            Total_Fd(i) = 0
            fi = (1-eta*b/sigma)/a/Cw/(d0(1)**eta)
            Fd_cur(i,1) = M0xCm * Cw * dd0*(d0(1)**(eta+sigma-epsilon))*(1+fi*Zgrid(i))**(-sigma*b/(sigma-eta*b))
            Total_Fd(i) = Fd_cur(i,1)
            do j=2, ni, 1
                fi = (1-eta*b/sigma)/a/Cw/(d0(j)**eta)
                Fd_cur(i,j) = M0xCm * Cw * dd0*(d0(j)**(eta+sigma-epsilon))*(1+fi*Zgrid(i))**(-sigma*b/(sigma-eta*b))
                if (mod(j,2).eq.0) then
                    Total_Fd(i) = Total_Fd(i) + 4*Fd_cur(i,j)
                else
                    Total_Fd(i) = Total_Fd(i) + 2*Fd_cur(i,j)
                endif 
            enddo
            fi = (1-eta*b/sigma)/a/Cw/(d0(ni+1)**eta)
            Fd_cur(i,ni+1) = M0xCm * Cw * dd0*(d0(ni+1)**(eta+sigma-epsilon))*(1+fi*Zgrid(i))**(-sigma*b/(sigma-eta*b)) 
            Total_Fd(i) = Total_Fd(i) + Fd_cur(i,ni+1)   
       
        Total_Fd(i) =  Total_Fd(i)/3
    enddo

    endif
    
   end subroutine
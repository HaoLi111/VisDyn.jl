using StaticArrays

# Each pixel is a parameter c. The common initial state is z = 0.
quadratic(z,k,c) = SVector(z[1]^2-z[2]^2+c[1],2*z[1]*z[2]+c[2])

# Rotation preserves q, giving dq/dt = 2q(q-1). The ellipsoid q = 1
# separates decay toward zero from outward motion.
function rotating_flow(u,t)
    x,y,z = u
    q = x*x+2*y*y+.65*z*z
    SVector(-sqrt(2.)*y,x/sqrt(2.),0.)+(q-1)*u
end

# A recurrent neural drift with local excitation and directed ring coupling.
function neural_drift(u,t)
    n = length(u)
    [tanh(1.4*u[i]+.3*u[mod1(i-1,n)])-u[i] for i in 1:n]
end

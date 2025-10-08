#By: Edgardo Caceres and Galymzhan Kozhayev

#First Assignment:

#1)

install.packages("OpenImageR")
library("OpenImageR")
setwd("C:/Users/marti/OneDrive/.Martin Caceres/.UC3M Master Statistics in Data Science/Programming in R/First Assignment")
Im=readImage("ISIC_0000199.jpg")

# we are going to modify it to 300, 350 pixels

?dim
dim(Im)
imageShow(Im)

m = matrix(1, 300, 350)
dim(m)


rows = nrow(m)
cols = ncol(m)
row_index = round(seq(1, nrow(Im), length.out = rows))
column_index = round(seq(1, ncol(Im), length.out = cols))

# new image with target size
Modified_picture = Im[row_index, column_index, ]
dim(Modified_picture)   # should be 300 350 3
# imageShow(Im_new_picture)  # optional

# keep the mini demos your prof used
dimen = dim(m)
temp = as.vector(m)
temp = matrix(temp, rows, cols)

v = 1:6
matrix(v, 2, 3)
matrix(v, 3, 2)
dim(m)

# build RGB vectors/data from the **resized** image
v1 = as.vector(Modified_picture[,,1])
v2 = as.vector(Modified_picture[,,2])
v3 = as.vector(Modified_picture[,,3])

data = cbind(v1, v2, v3)
data = data.frame(v1 = v1, v2 = v2, v3 = v3)
data

dim(Modified_picture)

#2)

#As we made the image 300x350 the total rows are 105,000.
X = cbind(v1, v2, v3)    


X_centered = scale(X, center = TRUE, scale = FALSE)  
covX = cov(X_centered)
eig  = eigen(covX)
D_inv_sqrt = diag(1 / sqrt(eig$values + 1e-12))     
W = eig$vectors %*% D_inv_sqrt
Z = X_centered %*% W                                

#We check the means for each channel and the covariance
colMeans(Z)
round(cov(Z), 3)

#3)

#We install the packages plotly and ggplot2 for this exercise
install.packages("plotly")
install.packages("ggplot2")
install.packages("OpenImageR")

library(plotly)
library(ggplot2)
library(OpenImageR) 

set.seed(7)  # reproducible k-means

# sizes (safe)
Height = dim(Modified_picture)[1]
Width  = dim(Modified_picture)[2]
stopifnot(is.matrix(Z), ncol(Z) == 3)
num_pixels = nrow(Z)

# ---- helpers ----
# unit vector from spherical angles (theta in [0,pi], phi in [0,2*pi))
u_from = function(theta, phi) c(sin(theta)*cos(phi), sin(theta)*sin(phi), cos(theta))

# Fisher index for a direction u on whitened data Z
fisher_J = function(u, Zmat) {
  u = u / sqrt(sum(u^2))
  y = as.vector(Zmat %*% u)                 # project pixels
  km = kmeans(y, centers = 2, nstart = 10)  # 2 classes
  m  = tapply(y, km$cluster, mean)
  v  = tapply(y, km$cluster, var)
  J  = (m[1] - m[2])^2 / (v[1] + v[2] + 1e-12)
  list(J = J, y = y, km = km, means = m)
}

# ---- (speed) build the Fisher surface on a subsample ----
sub_n = min(30000, num_pixels)
idx   = sample.int(num_pixels, sub_n)
Z_sub = Z[idx, , drop = FALSE]

thetas = seq(0, pi, length.out = 36)
phis   = seq(0, 2*pi, length.out = 72)
Jsurf  = matrix(NA_real_, nrow = length(thetas), ncol = length(phis))

for (i in seq_along(thetas)) {
  for (j in seq_along(phis)) {
    Jsurf[i, j] = fisher_J(u_from(thetas[i], phis[j]), Z_sub)$J
  }
}

# ---- 1) Optimization surface (Plotly) ----
p <- plot_ly(x = thetas, y = phis, z = ~t(Jsurf)) |>
  add_surface() |>
  layout(scene = list(xaxis = list(title = "Theta"),
                      yaxis = list(title = "Phi"),
                      zaxis = list(title = "Fisher index")))
print(p)  # ensure it shows even when sourcing the script

# ---- best direction from grid ----
best_idx   = which(Jsurf == max(Jsurf, na.rm = TRUE), arr.ind = TRUE)
theta_best = thetas[best_idx[1]]
phi_best   = phis[best_idx[2]]
u_best     = u_from(theta_best, phi_best)

# ---- 2) Project ALL pixels with best u ----
res = fisher_J(u_best, Z)
y   = res$y
km  = res$km

# ---- 3) Histogram (English; save ticks to reuse) ----
h <- hist(
  y,
  breaks = 60,
  main   = "Projected values",
  xlab   = "Projected intensity",
  ylab   = "Frequency",
  col    = "grey90",
  border = "grey40"
)

# Reuse these ticks for the image and the mask
x_ticks <- pretty(range(h$breaks), n = 8)
y_ticks <- pretty(c(0, max(h$counts)), n = 6)

# ---- 4) Projected grayscale image (scale to [0,1]) ----
y0 <- (y - min(y)) / (max(y) - min(y) + 1e-12)
proj_img <- matrix(y0, nrow = Height, ncol = Width, byrow = FALSE)

# helper: map real intensity ticks to [0,1] axis coordinates
.rescale01 <- function(v, from) (v - from[1]) / (from[2] - from[1])

par(mar = c(5,5,2,2), mgp = c(2.2, 0.7, 0))
image(
  t(proj_img[Height:1, ]),
  col  = gray.colors(256),
  axes = FALSE
)
axis(1,
     at     = .rescale01(x_ticks, from = range(y)),
     labels = round(x_ticks, 1))
axis(2,
     at     = seq(0, 1, length.out = length(y_ticks)),
     labels = y_ticks)
mtext("Projected intensity", side = 1, line = 2.2)
mtext("Frequency",           side = 2, line = 2.5)
box()

# ---- 5) 2-class mask (center = WHITE; same ticks/labels) ----
lesion_label <- which.max(res$means)            # center white
mask_vec <- as.numeric(km$cluster == lesion_label)
mask <- matrix(mask_vec, nrow = Height, ncol = Width, byrow = FALSE)

par(mar = c(5,5,2,2), mgp = c(2.2, 0.7, 0))
image(
  t(mask[Height:1, ]),
  col  = c("black","white"),
  axes = FALSE
)
axis(1,
     at     = .rescale01(x_ticks, from = range(y)),
     labels = round(x_ticks, 1))
axis(2,
     at     = seq(0, 1, length.out = length(y_ticks)),
     labels = y_ticks)
mtext("Projected intensity", side = 1, line = 2.2)
mtext("Frequency",           side = 2, line = 2.5)
box()



for(theta in 1:360){
  for(phi in 1:180){
    x=cos(theta*pi/180)*sin(theta*pi/180) #Careful you have to convert degrees to radians
    y=sin(theta*pi/180)*sin(phi*pi/180)
    z=sin(phi*pi/180)
    proj=x*z[,1]+y*z[,2]+z*Z[,3]
    
  }
}


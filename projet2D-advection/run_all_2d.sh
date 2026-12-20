#!/bin/bash
set -e

echo "Compilation du solveur 2D..."
gfortran -g -fbacktrace -fcheck=all parameters.f90 solver_2d.f90 vtk_writer_2d.f90 main_2d.f90 -o run_2d

echo "Exécution de la simulation Fortran 2D..."
./run_2d

echo "Génération de l'animation ParaView..."
python3 post_processing_2d.py

echo "Conversion de la vidéo en MP4..."
ffmpeg -y -i output/advection_2d.avi -c:v libx264 -pix_fmt yuv420p output/advection_2d.mp4

echo "Tracé des courbes de convergence 2D..."
python3 plot_convergence_2d.py

echo "Pipeline 2D terminé avec succès !"

# chmod +x run_all_2d.sh
# ./run_all_2d.sh
"""Chunk-wise profile and spectrum accumulation."""
import numpy as np
from .materials import mu_en, MEV_PER_G_TO_GY

class Profiles:
    def __init__(self, edges, strip, center, offaxis):
        self.edges = edges
        self.x = (edges[1:]+edges[:-1])/2
        self.strip, self.center, self.offaxis = strip,center,offaxis
        self.ebins = np.linspace(0,20,401)
        self.spectra = np.zeros((3,400),dtype=np.int64)
        self.count = np.zeros(len(self.x),dtype=np.int64)
        self.energy_count = np.zeros(len(self.x))
        self.phi = np.zeros(len(self.x)); self.psi = np.zeros(len(self.x)); self.kerma = np.zeros(len(self.x))

    def add(self, r):
        strip = np.abs(r.y)<self.strip
        c = strip & (np.abs(r.x)<self.center)
        off = strip & (np.abs(r.x)>=self.offaxis[0]) & (np.abs(r.x)<self.offaxis[1])
        for j,mask in enumerate((slice(None),c,off)):
            self.spectra[j] += np.histogram(r.E[mask],self.ebins)[0]
        x,E,w = r.x[strip],r.E[strip],r.w[strip]
        self.count += np.histogram(x,self.edges)[0]
        for arr,weights in ((self.energy_count,E),(self.phi,1/w),(self.psi,E/w),(self.kerma,E*mu_en(E)/w)):
            arr += np.histogram(x,self.edges,weights=weights)[0]

    def result(self, histories=None, min_counts=100, min_relative=.05):
        area = np.diff(self.edges)*2*self.strip*(histories or 1)
        peak = self.count.max()
        gate = (self.count>=min_counts) & (self.count>=min_relative*peak) & (self.count>0)
        mean = np.divide(self.energy_count,self.count,out=np.full(len(self.x),np.nan),where=self.count>0)
        scalar_mean = np.divide(self.psi,self.phi,out=np.full(len(self.x),np.nan),where=self.phi>0)
        return dict(x_cm=self.x, counts=self.count, mean_energy_MeV=mean,
                    scalar_mean_energy_MeV=scalar_mean, gate=gate,
                    scalar_fluence_cm2=self.phi/area, energy_fluence_MeV_cm2=self.psi/area,
                    kerma_Gy=self.kerma/area*MEV_PER_G_TO_GY)

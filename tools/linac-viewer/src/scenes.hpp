#pragma once
#include "linac/core.hpp"
#include <QApplication>
#include <QMainWindow>
#include <QWidget>
#include <QVBoxLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QPushButton>
#include <QSlider>
#include <QCheckBox>
#include <QComboBox>
#include <QFileDialog>
#include <QMessageBox>
#include <QTimer>
#include <QElapsedTimer>
#include <QTabWidget>
#include <QImage>
#include <QPixmap>
#include <QSurfaceFormat>
#include <QVTKOpenGLNativeWidget.h>
#include <vtkActor.h>
#include <vtkCamera.h>
#include <vtkContourFilter.h>
#include <vtkCubeSource.h>
#include <vtkDoubleArray.h>
#include <vtkGenericOpenGLRenderWindow.h>
#include <vtkMatrix4x4.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPolyData.h>
#include <stdexcept>
#include <vtkPolyDataMapper.h>
#include <vtkProperty.h>
#include <vtkRectilinearGrid.h>
#include <vtkRenderer.h>
#include <vtkSmartPointer.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <numbers>
#include <string>
using namespace linac;
namespace {
using Actor = vtkSmartPointer<vtkActor>;
struct Box {
    vtkSmartPointer<vtkCubeSource> cube;
    Actor actor;
};
Box box(vtkRenderer *r, double red, double green, double blue, double alpha = 1) {
    Box b{vtkSmartPointer<vtkCubeSource>::New(), Actor::New()};
    vtkNew<vtkPolyDataMapper> mapper;
    mapper->SetInputConnection(b.cube->GetOutputPort());
    b.actor->SetMapper(mapper);
    b.actor->GetProperty()->SetColor(red, green, blue);
    b.actor->GetProperty()->SetOpacity(alpha);
    r->AddActor(b.actor);
    return b;
}
void bounds(Box &b, double x0, double x1, double y0, double y1, double z0, double z1) {
    b.cube->SetBounds(x0, x1, y0, y1, z0, z1);
}
void rotate(Box &b, double g, double c) {
    vtkNew<vtkMatrix4x4> m;
    m->Identity();
    auto x = to_room({1, 0, 0}, g, c), y = to_room({0, 1, 0}, g, c), z = to_room({0, 0, 1}, g, c);
    std::array<Vec3, 3> cols{x, y, z};
    for (int i = 0; i < 3; ++i) {
        m->SetElement(0, i, cols[i].x);
        m->SetElement(1, i, cols[i].y);
        m->SetElement(2, i, cols[i].z);
    }
    b.actor->SetUserMatrix(m);
}
void couch_rotate(Box &b, double c) { rotate(b, 0, c); }

class Scenes : public QObject {
    Machine machine_;
    QLabel *dose_info_;
    State last_;
    vtkNew<vtkRenderer> scene_, dose_scene_;
    vtkNew<vtkGenericOpenGLRenderWindow> rw_, dose_rw_;
    QVTKOpenGLNativeWidget *view_, *dose_view_;
    Box head_, source_, primary_, filter_, monitor_, gantry_, couch_, phantom_, beam_;
    std::vector<Box> a_, b_, jaws_;
    QCheckBox *show_head_, *show_gantry_, *show_beam_;
    void make_geometry() {
        scene_->RemoveAllViewProps();
        a_.clear();
        b_.clear();
        jaws_.clear();
        double s = machine_.sad;
        head_ = box(scene_, .65, .72, .8, .12);
        bounds(head_, -180, 180, -180, 180, s - machine_.mlc_distance - 60, s + 45);
        gantry_ = box(scene_, .3, .38, .5, .23);
        bounds(gantry_, -230, 230, -240, 240, s + 45, s + 185);
        source_ = box(scene_, 1, .7, .15);
        bounds(source_, -8, 8, -8, 8, s - 3, s + 3);
        primary_ = box(scene_, .55, .55, .6, .25);
        bounds(primary_, -80, 80, -80, 80, s - 100, s - 55);
        filter_ = box(scene_, .82, .65, .3, .5);
        bounds(filter_, -55, 55, -55, 55, s - 180, s - 155);
        monitor_ = box(scene_, .25, .85, .8, .45);
        bounds(monitor_, -90, 90, -90, 90, s - 240, s - 228);
        couch_ = box(scene_, .25, .28, .32);
        bounds(couch_, -250, 250, -650, 650, -180, -155);
        phantom_ = box(scene_, .35, .7, .9, .22);
        bounds(phantom_, -150, 150, -150, 150, -150, 150);
        beam_ = box(scene_, .9, .85, .2, .12);
        bounds(beam_, -2, 2, -2, 2, 0, s);
        for (int i = 0; i < 4; ++i)
            jaws_.push_back(box(scene_, .78, .55, .22, .83));
        for (std::size_t i = 0; i + 1 < machine_.edges.size(); ++i) {
            a_.push_back(box(scene_, .20, .69, .85));
            b_.push_back(box(scene_, .9, .43, .46));
        }
        scene_->ResetCamera();
        auto *cam = scene_->GetActiveCamera();
        cam->SetFocalPoint(0, 0, 350);
        cam->SetPosition(1900, -2200, 1500);
        cam->SetViewUp(0, 0, 1);
        scene_->ResetCameraClippingRange();
    }

  public:
    void setMachine(const Machine &m) {
        machine_ = m;
        make_geometry();
    }
    void updateFrame(const State &s) {
        if (&s != &last_)
            last_ = s;
        double z = machine_.sad - machine_.mlc_distance, th = machine_.leaf_thickness / 2,
               sc = machine_.scale(machine_.mlc_distance), reach = (machine_.leaf_travel + 70) * sc;
        for (std::size_t i = 0; i < a_.size(); ++i) {
            double y0 = machine_.edges[i] * sc, y1 = machine_.edges[i + 1] * sc;
            bounds(a_[i], s.a[i] * sc - reach, s.a[i] * sc, y0, y1, z - th, z + th);
            bounds(b_[i], s.b[i] * sc, s.b[i] * sc + reach, y0, y1, z - th, z + th);
            rotate(a_[i], s.gantry, s.collimator);
            rotate(b_[i], s.gantry, s.collimator);
        }
        sc = machine_.scale(machine_.jaw_distance);
        z = machine_.sad - machine_.jaw_distance;
        th = machine_.jaw_thickness / 2;
        double r = (machine_.jaw_travel + 70) * sc;
        bounds(jaws_[0], s.jaws[0] * sc - r, s.jaws[0] * sc, -r, r, z - th, z + th);
        bounds(jaws_[1], s.jaws[1] * sc, s.jaws[1] * sc + r, -r, r, z - th, z + th);
        bounds(jaws_[2], -r, r, s.jaws[2] * sc - r, s.jaws[2] * sc, z - th, z + th);
        bounds(jaws_[3], -r, r, s.jaws[3] * sc, s.jaws[3] * sc + r, z - th, z + th);
        for (auto &j : jaws_)
            rotate(j, s.gantry, s.collimator);
        for (auto *obj : {&head_, &gantry_, &source_, &primary_, &filter_, &monitor_, &beam_})
            rotate(*obj, s.gantry, 0);
        couch_rotate(couch_, s.couch);
        couch_rotate(phantom_, s.couch);
        head_.actor->SetVisibility(show_head_->isChecked());
        gantry_.actor->SetVisibility(show_gantry_->isChecked());
        for (auto *obj : {&source_, &primary_, &filter_, &monitor_})
            obj->actor->SetVisibility(show_head_->isChecked());
        beam_.actor->SetVisibility(show_beam_->isChecked() && s.beam_on);
        scene_->ResetCameraClippingRange();
        if (view_->isVisible())
            rw_->Render();
    }
    void open_dose() {
        auto p = QFileDialog::getOpenFileName(dose_view_, "Open EGSnrc dose", {},
                                              "Dose (*.3ddose);;All files (*)");
        if (p.isEmpty())
            return;
        try {
            show_dose(p.toStdString());
        } catch (const std::exception &e) {
            QMessageBox::critical(dose_view_, "Dose error", e.what());
        }
    }
    void show_dose(const std::filesystem::path &p) {
        auto d = load_dose(p);
        if (*std::min_element(d.n.begin(), d.n.end()) < 2 || d.maximum() <= 0)
            throw std::runtime_error(
                "Isosurfaces require at least 2 voxels per axis and positive maximum");
        vtkNew<vtkRectilinearGrid> grid;
        grid->SetDimensions(d.n.data());
        std::array<vtkSmartPointer<vtkDoubleArray>, 3> coordinates;
        for (int k = 0; k < 3; ++k) {
            coordinates[k] = vtkSmartPointer<vtkDoubleArray>::New();
            for (int i = 0; i < d.n[k]; ++i)
                coordinates[k]->InsertNextValue((d.edges_mm[k][i] + d.edges_mm[k][i + 1]) / 2);
        }
        grid->SetXCoordinates(coordinates[0]);
        grid->SetYCoordinates(coordinates[1]);
        grid->SetZCoordinates(coordinates[2]);
        vtkNew<vtkDoubleArray> scalars;
        scalars->SetName("Relative dose");
        scalars->SetNumberOfValues(static_cast<vtkIdType>(d.values.size()));
        double mx = d.maximum();
        for (std::size_t i = 0; i < d.values.size(); ++i)
            scalars->SetValue(static_cast<vtkIdType>(i), d.values[i] / mx);
        grid->GetPointData()->SetScalars(scalars);
        dose_scene_->RemoveAllViewProps();
        std::array<double, 4> levels{.2, .5, .8, .95};
        std::array<std::array<double, 3>, 4> colors{
            {{.2, .5, 1}, {.1, .9, .5}, {1, .75, .15}, {1, .2, .2}}};
        for (int i = 0; i < 4; ++i) {
            vtkNew<vtkContourFilter> contour;
            contour->SetInputData(grid);
            contour->SetValue(0, levels[i]);
            vtkNew<vtkPolyDataMapper> mapper;
            mapper->SetInputConnection(contour->GetOutputPort());
            mapper->ScalarVisibilityOff();
            vtkNew<vtkActor> actor;
            actor->SetMapper(mapper);
            actor->GetProperty()->SetColor(colors[i][0], colors[i][1], colors[i][2]);
            actor->GetProperty()->SetOpacity(.18 + .12 * i);
            dose_scene_->AddActor(actor);
        }
        auto outline = box(dose_scene_, .8, .8, .8);
        bounds(outline, d.edges_mm[0].front(), d.edges_mm[0].back(), d.edges_mm[1].front(),
               d.edges_mm[1].back(), d.edges_mm[2].front(), d.edges_mm[2].back());
        outline.actor->GetProperty()->SetRepresentationToWireframe();
        dose_scene_->ResetCamera();
        dose_rw_->Render();
        dose_info_->setText(QString("%1 × %2 × %3 voxels | raw maximum %4 | 20% blue, 50% green, 80% "
                                    "gold, 95% red | native dose coordinates (mm)")
                                .arg(d.n[0])
                                .arg(d.n[1])
                                .arg(d.n[2])
                                .arg(mx, 0, 'g', 6));
    }

  public:
    Scenes(QTabWidget *tabs) {
        auto *main = new QWidget;
        tabs->addTab(main, "3D schematic");
        auto *layout = new QVBoxLayout(main);
        auto *row = new QHBoxLayout;
        layout->addLayout(row, 1);
        view_ = new QVTKOpenGLNativeWidget;
        view_->setRenderWindow(rw_.GetPointer());
        rw_->AddRenderer(scene_);
        scene_->SetBackground(.07, .09, .13);
        row->addWidget(view_, 1);

        auto *controls = new QHBoxLayout;
        layout->addLayout(controls);
        show_head_ = new QCheckBox("Head components");
        show_head_->setChecked(true);
        controls->addWidget(show_head_);
        show_gantry_ = new QCheckBox("Gantry housing");
        show_gantry_->setChecked(true);
        controls->addWidget(show_gantry_);
        show_beam_ = new QCheckBox("Central ray");
        show_beam_->setChecked(true);
        controls->addWidget(show_beam_);
        controls->addStretch();
        auto *dose_tab = new QWidget;
        tabs->addTab(dose_tab, "Dose (separate coordinates)");
        auto *dl = new QVBoxLayout(dose_tab);
        auto *open = new QPushButton("Open .3ddose");
        dl->addWidget(open);
        dose_info_ = new QLabel("No dose loaded. No machine/patient registration assumed.");
        dl->addWidget(dose_info_);
        dose_view_ = new QVTKOpenGLNativeWidget;
        dose_view_->setRenderWindow(dose_rw_.GetPointer());
        dose_rw_->AddRenderer(dose_scene_);
        dose_scene_->SetBackground(.07, .09, .13);
        dl->addWidget(dose_view_, 1);
        connect(open, &QPushButton::clicked, this, [this] { open_dose(); });

        for (auto *check : {show_head_, show_gantry_, show_beam_})
            connect(check, &QCheckBox::toggled, this, [this] {
                if (!last_.a.empty())
                    updateFrame(last_);
            });
    }
};
} // namespace

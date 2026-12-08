#include "mainwindow.h"
#include <QLabel>

MainWindow::MainWindow(QWidget *parent) : QMainWindow(parent) {
    setWindowTitle("TORQ ANALYZER");
    resize(900, 600);
    auto *label = new QLabel("TORQ ANALYZER - ambiente configurado (ETAPA 1)", this);
    label->setAlignment(Qt::AlignCenter);
    setCentralWidget(label);
}
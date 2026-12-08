#include "mainwindow.h"

#include <QApplication>

int main(int argc, char *argv[])
{
    QApplication app(argc, argv);

    QApplication::setApplicationName("TORQ ANALYZER");
    QApplication::setOrganizationName("TORQ ANALYZER");

    MainWindow window;
    window.show();

    return app.exec();
}
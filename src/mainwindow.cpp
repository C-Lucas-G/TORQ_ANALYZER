
#include "mainwindow.h"

#include "geometry.h"
#include "torsion.h"

#include <QComboBox>
#include <QAbstractItemView>
#include <QColor>
#include <QFile>
#include <QGridLayout>
#include <QIODevice>
#include <QRegularExpression>
#include <QStringList>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QFormLayout>
#include <QFutureWatcher>
#include <QGroupBox>
#include <QHeaderView>
#include <QLabel>
#include <QMessageBox>
#include <QPlainTextEdit>
#include <QPushButton>
#include <QSplitter>
#include <QTableWidget>
#include <QTabWidget>
#include <QVBoxLayout>
#include <QHBoxLayout>
#include <QPainter>
#include <QPainterPath>
#include <QScrollArea>
#include <QStatusBar>
#include <QStringConverter>
#include <QTextStream>
#include <QtConcurrent/QtConcurrentRun>
#include <QLocale>
#include <QPointer>
#include <QFrame>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <vector>

namespace {

constexpr double kMmToM = 1.0e-3;
constexpr double kMpaToPa = 1.0e6;
constexpr double kGpaToPa = 1.0e9;
constexpr double kKnMToNm = 1.0e3;

QString number(double value, int precision = 5) {
    if (!std::isfinite(value)) return QStringLiteral("—");
    return QLocale(QLocale::Portuguese, QLocale::Brazil).toString(value, 'g', precision);
}

QDoubleSpinBox *makeSpin(double value, double min, double max, int decimals,
                         const QString &suffix = {}) {
    auto *spin = new QDoubleSpinBox;
    spin->setRange(min, max);
    spin->setDecimals(decimals);
    spin->setValue(value);
    spin->setSuffix(suffix);
    spin->setAccelerated(true);
    spin->setKeyboardTracking(false);
    spin->setMinimumWidth(125);
    return spin;
}

bool parseLoops(const QString &text, std::vector<std::vector<torq::Point>> &loops,
                QString &error, bool allowBlankGroups) {
    loops.clear();
    std::vector<torq::Point> current;
    const QStringList lines = text.split('\n');

    for (QString line : lines) {
        line = line.trimmed();

        if (line.isEmpty()) {
            if (!current.empty()) {
                loops.push_back(current);
                current.clear();
            } else if (!allowBlankGroups) {
                continue;
            }
            continue;
        }

        line.replace(',', '.');

        const QStringList values = line.split(
            QRegularExpression(QStringLiteral("[;\\s]+")),
            Qt::SkipEmptyParts
        );

        if (values.size() != 2) {
            error = QStringLiteral(
                "Cada linha deve conter duas coordenadas no formato x;y (em mm)."
            );
            return false;
        }

        bool okX = false;
        bool okY = false;

        const double x = QLocale::c().toDouble(values[0], &okX);
        const double y = QLocale::c().toDouble(values[1], &okY);

        if (!okX || !okY || !std::isfinite(x) || !std::isfinite(y)) {
            error = QStringLiteral(
                "Há coordenadas inválidas. Use números finitos no formato x;y."
            );
            return false;
        }

        current.push_back({x * kMmToM, y * kMmToM});
    }

    if (!current.empty()) {
        loops.push_back(current);
    }

    if (loops.empty() || loops.front().size() < 3) {
        error = QStringLiteral(
            "Informe pelo menos três vértices para o contorno."
        );
        return false;
    }

    return true;
}

class SectionPreview final : public QWidget {
public:
    explicit SectionPreview(QWidget *parent = nullptr)
        : QWidget(parent) {
        setMinimumSize(240, 210);
        setSizePolicy(
            QSizePolicy::Expanding,
            QSizePolicy::Expanding
        );
    }

    void setSection(const torq::Geometry &geometry, bool valid) {
        geometry_ = geometry;
        valid_ = valid;
        update();
    }

protected:
    void paintEvent(QPaintEvent *) override {
        QPainter p(this);

        p.setRenderHint(QPainter::Antialiasing);
        p.fillRect(rect(), palette().base());

        p.setPen(QPen(
            palette().mid().color(),
            1,
            Qt::DashLine
        ));

        p.drawLine(
            width() / 2,
            12,
            width() / 2,
            height() - 12
        );

        p.drawLine(
            12,
            height() / 2,
            width() - 12,
            height() / 2
        );

        QRectF bounds;

        auto include = [&bounds](
            const std::vector<torq::Point> &poly
        ) {
            for (const auto &pt : poly) {
                if (bounds.isNull()) {
                    bounds = QRectF(
                        pt.x,
                        pt.y,
                        0.000001,
                        0.000001
                    );
                } else {
                    bounds |= QRectF(
                        pt.x,
                        pt.y,
                        0.000001,
                        0.000001
                    );
                }
            }
        };

        if (
            geometry_.type == torq::SectionType::CircularSolid ||
            geometry_.type == torq::SectionType::CircularHollow
        ) {
            const double d = geometry_.outerDiameter;

            bounds = QRectF(
                -d / 2,
                -d / 2,
                d,
                d
            );

        } else if (
            geometry_.type == torq::SectionType::RectangularSolid ||
            geometry_.type == torq::SectionType::RectangularHollow
        ) {
            bounds = QRectF(
                -geometry_.width / 2,
                -geometry_.height / 2,
                geometry_.width,
                geometry_.height
            );

        } else if (
            geometry_.type == torq::SectionType::ThinWallClosed
        ) {
            include(geometry_.midline);

        } else {
            include(geometry_.outer);
        }

        if (
            bounds.isNull() ||
            bounds.width() <= 0 ||
            bounds.height() <= 0
        ) {
            p.setPen(palette().text().color());

            p.drawText(
                rect(),
                Qt::AlignCenter,
                QStringLiteral(
                    "A prévia da seção aparecerá aqui"
                )
            );

            return;
        }

        
const QRectF area = QRectF(24, 24, width() - 48, height() - 48);

const double scale = std::min(
    area.width() / bounds.width(),
    area.height() / bounds.height()
) * 0.82;

// Centro geométrico dos limites da seção
const QPointF boundsCenter = bounds.center();

// Transforma as coordenadas para centralizar a geometria
auto mapPoint = [&](const torq::Point &pt) {
    return QPointF(
        width() / 2.0 + (pt.x - boundsCenter.x()) * scale,
        height() / 2.0 - (pt.y - boundsCenter.y()) * scale
    );
};


        p.save();
        p.translate(0, 0);

        const QColor fill = valid_
            ? QColor(45, 125, 210, 65)
            : QColor(130, 130, 130, 45);

        p.setBrush(fill);

        p.setPen(QPen(
            valid_
                ? QColor(35, 115, 205)
                : palette().text().color(),
            2
        ));

        auto polygonPath = [&](const std::vector<torq::Point> &poly) {
            QPainterPath path;

            if (poly.empty()) {
                return path;
            }

            path.moveTo(mapPoint(poly.front()));

            for (size_t i = 1; i < poly.size(); ++i) {
                path.lineTo(mapPoint(poly[i]));
            }

            path.closeSubpath();

            return path;
        };

        if (
            geometry_.type == torq::SectionType::CircularSolid ||
            geometry_.type == torq::SectionType::CircularHollow
        ) {
            const double d = geometry_.outerDiameter;

            const QRectF outer(
                width() / 2.0 - d * scale / 2.0,
                height() / 2.0 - d * scale / 2.0,
                d * scale,
                d * scale
            );

            p.drawEllipse(outer);

            if (
                geometry_.type == torq::SectionType::CircularHollow &&
                geometry_.innerDiameter > 0
            ) {
                const double di = geometry_.innerDiameter;

                p.setBrush(palette().base());

                p.drawEllipse(
                    QRectF(
                        width() / 2.0 - di * scale / 2.0,
                        height() / 2.0 - di * scale / 2.0,
                        di * scale,
                        di * scale
                    )
                );
            }

        } else if (
            geometry_.type == torq::SectionType::RectangularSolid ||
            geometry_.type == torq::SectionType::RectangularHollow
        ) {
            const QRectF outer(
                width() / 2.0 - geometry_.width * scale / 2.0,
                height() / 2.0 - geometry_.height * scale / 2.0,
                geometry_.width * scale,
                geometry_.height * scale
            );

            p.drawRect(outer);

            if (
                geometry_.type == torq::SectionType::RectangularHollow
            ) {
                const double wi =
                    geometry_.width - 2 * geometry_.wallThickness;

                const double hi =
                    geometry_.height - 2 * geometry_.wallThickness;

                p.setBrush(palette().base());

                p.drawRect(
                    QRectF(
                        width() / 2.0 - wi * scale / 2.0,
                        height() / 2.0 - hi * scale / 2.0,
                        wi * scale,
                        hi * scale
                    )
                );
            }

        } else if (
            geometry_.type == torq::SectionType::ThinWallClosed
        ) {
            p.setBrush(Qt::NoBrush);

            QPainterPath path =
                polygonPath(geometry_.midline);

            p.setPen(QPen(
                QColor(35, 115, 205),
                5,
                Qt::SolidLine,
                Qt::RoundCap,
                Qt::RoundJoin
            ));

            p.drawPath(path);

        } else {
            p.drawPath(polygonPath(geometry_.outer));

            if (
                geometry_.type == torq::SectionType::CustomHollow
            ) {
                p.setBrush(palette().base());

                for (const auto &hole : geometry_.holes) {
                    p.drawPath(polygonPath(hole));
                }
            }
        }

        p.restore();

        p.setPen(palette().text().color());

        p.drawText(
            QRect(
                8,
                height() - 22,
                width() - 16,
                18
            ),
            Qt::AlignCenter,
            QStringLiteral(
                "Prévia esquemática — não representa escala de fabricação"
            )
        );
    }

private:
    torq::Geometry geometry_;
    bool valid_ = false;
};

} // namespace

struct MainWindow::Impl {
    MainWindow *owner = nullptr;

    QComboBox *sectionType = nullptr;

    QDoubleSpinBox *outerD = nullptr;
    QDoubleSpinBox *innerD = nullptr;

    QDoubleSpinBox *width = nullptr;
    QDoubleSpinBox *height = nullptr;
    QDoubleSpinBox *thickness = nullptr;

    QDoubleSpinBox *torque = nullptr;
    QDoubleSpinBox *length = nullptr;
    QDoubleSpinBox *shearModulus = nullptr;

    QDoubleSpinBox *allowable = nullptr;
    QDoubleSpinBox *resolution = nullptr;

    QPlainTextEdit *vertices = nullptr;
    QPlainTextEdit *holes = nullptr;
    QPlainTextEdit *queryPoints = nullptr;

    QLabel *geometryLabel = nullptr;
    QLabel *materialLabel = nullptr;
    QLabel *loadLabel = nullptr;

    QLabel *tauMax = nullptr;
    QLabel *twist = nullptr;
    QLabel *torsionJ = nullptr;
    QLabel *safety = nullptr;

    QLabel *method = nullptr;
    QLabel *warnings = nullptr;

    QPushButton *analyzeButton = nullptr;
    QPushButton *exportButton = nullptr;

    QTableWidget *pointsTable = nullptr;
    SectionPreview *preview = nullptr;

    QFutureWatcher<torq::AnalysisResult> *watcher = nullptr;

    torq::AnalysisResult lastResult;
    bool hasResult = false;

    QWidget *inputPanel = nullptr;

    QWidget *outerDRow = nullptr;
    QWidget *innerDRow = nullptr;
    QWidget *widthRow = nullptr;
    QWidget *heightRow = nullptr;
    QWidget *thicknessRow = nullptr;
    QWidget *verticesRow = nullptr;
    QWidget *holesRow = nullptr;

    QWidget *makeRow(
        const QString &label,
        QWidget *field,
        QWidget *parent
    ) {
        auto *row = new QWidget(parent);

        auto *layout = new QHBoxLayout(row);
        layout->setContentsMargins(0, 0, 0, 0);

        auto *caption = new QLabel(label, row);
        caption->setMinimumWidth(155);

        layout->addWidget(caption);
        layout->addWidget(field, 1);

        return row;
    }

    void setRow(QWidget *row, bool visible) {
        if (row) {
            row->setVisible(visible);
        }
    }

    bool buildInputs(
        torq::Geometry &g,
        QString &error
    ) const {
        const int type = sectionType->currentIndex();

        switch (type) {
        case 0:
            g = torq::makeCircularSolid(
                outerD->value() * kMmToM
            );
            break;

        case 1:
            g = torq::makeCircularHollow(
                outerD->value() * kMmToM,
                innerD->value() * kMmToM
            );
            break;

        case 2:
            g = torq::makeRectangularSolid(
                width->value() * kMmToM,
                height->value() * kMmToM
            );
            break;

        case 3:
            g = torq::makeRectangularHollow(
                width->value() * kMmToM,
                height->value() * kMmToM,
                thickness->value() * kMmToM
            );
            break;

        case 4: {
            std::vector<std::vector<torq::Point>> loops;

            if (!parseLoops(
                    vertices->toPlainText(),
                    loops,
                    error,
                    false
                )) {
                return false;
            }

            g = torq::makeThinWallClosedUniform(
                loops.front(),
                thickness->value() * kMmToM
            );

            break;
        }

        case 5: {
            std::vector<std::vector<torq::Point>> loops;

            if (!parseLoops(
                    vertices->toPlainText(),
                    loops,
                    error,
                    false
                )) {
                return false;
            }

            g = torq::makeCustomSolid(loops.front());

            break;
        }

        case 6: {
            std::vector<std::vector<torq::Point>> outerLoops;
            std::vector<std::vector<torq::Point>> holeLoops;

            if (!parseLoops(
                    vertices->toPlainText(),
                    outerLoops,
                    error,
                    false
                )) {
                return false;
            }

            if (!parseLoops(
                    holes->toPlainText(),
                    holeLoops,
                    error,
                    true
                )) {
                return false;
            }

            g = torq::makeCustomHollow(
                outerLoops.front(),
                holeLoops
            );

            break;
        }

        default:
            error = QStringLiteral(
                "Tipo de seção não reconhecido."
            );
            return false;
        }

        return true;
    }

    std::vector<torq::Point> buildQueryPoints(
        QString &error
    ) const {
        std::vector<torq::Point> result;

        const QString text =
            queryPoints->toPlainText().trimmed();

        if (text.isEmpty()) {
            return result;
        }

        const QStringList lines = text.split('\n');

        for (QString line : lines) {
            line = line.trimmed();

            if (line.isEmpty()) {
                continue;
            }

            line.replace(',', '.');

            const QStringList values = line.split(
                QRegularExpression(QStringLiteral("[;\\s]+")),
                Qt::SkipEmptyParts
            );

            if (values.size() != 2) {
                error = QStringLiteral(
                    "Cada ponto deve conter duas coordenadas no formato x;y (em mm)."
                );
                return {};
            }

            bool okX = false;
            bool okY = false;

            const double x =
                QLocale::c().toDouble(values[0], &okX);

            const double y =
                QLocale::c().toDouble(values[1], &okY);

            if (
                !okX ||
                !okY ||
                !std::isfinite(x) ||
                !std::isfinite(y)
            ) {
                error = QStringLiteral(
                    "Há coordenadas inválidas nos pontos de consulta."
                );
                return {};
            }

            result.push_back({
                x * kMmToM,
                y * kMmToM
            });
        }

        return result;
    }

    void invalidateResult() {
        hasResult = false;
        exportButton->setEnabled(false);
    }

    void updateFields() {
        const int type = sectionType->currentIndex();

        setRow(outerDRow, type == 0 || type == 1);
        setRow(innerDRow, type == 1);

        setRow(widthRow, type == 2 || type == 3);
        setRow(heightRow, type == 2 || type == 3);

        setRow(thicknessRow, type == 3 || type == 4);

        setRow(verticesRow, type >= 4);
        setRow(holesRow, type == 6);

        if (type == 4) {
            vertices->setPlaceholderText(
                QStringLiteral(
                    "Vértices da linha média, um por linha: x;y\n"
                    "Ex.: -50;-50\n"
                    "50;-50\n"
                    "50;50\n"
                    "-50;50"
                )
            );
        } else {
            vertices->setPlaceholderText(
                QStringLiteral(
                    "Vértices do contorno externo, um por linha: x;y\n"
                    "Ex.: -50;-50\n"
                    "50;-50\n"
                    "50;50\n"
                    "-50;50"
                )
            );
        }

        holes->setPlaceholderText(
            QStringLiteral(
                "Cada furo em um bloco separado por linha em branco.\n"
                "Ex.:\n"
                "-10;-10\n"
                "10;-10\n"
                "10;10\n"
                "-10;10"
            )
        );

        invalidateResult();
        preview->update();
    }

    void updatePreview() {
        torq::Geometry g;
        QString error;

        const bool ok = buildInputs(g, error);

        if (ok) {
            preview->setSection(g, true);
        } else {
            preview->setSection(
                torq::Geometry{},
                false
            );
        }
    }

    void showErrors(
        const std::vector<std::string> &errors
    ) {
        QString message;

        for (const auto &e : errors) {
            message += QString::fromStdString(e) + '\n';
        }

        QMessageBox::warning(
            owner,
            QStringLiteral("Verifique os dados"),
            message.trimmed()
        );
    }

    void displayResult(
        const torq::AnalysisResult &r
    ) {
        lastResult = r;
        hasResult = r.valid;

        exportButton->setEnabled(r.valid);

        if (!r.valid) {
            showErrors(r.errors);
            return;
        }

        geometryLabel->setText(
            QString::fromStdString(r.sectionName)
        );

        materialLabel->setText(
            QString::fromStdString(r.materialName)
        );

        loadLabel->setText(
            QStringLiteral("%1 kN·m | %2 mm")
                .arg(
                    number(torque->value(), 5),
                    number(length->value(), 5)
                )
        );

        tauMax->setText(
            number(r.tauMax / kMpaToPa) +
            QStringLiteral(" MPa")
        );

        twist->setText(
            number(r.twistAngleDeg) +
            QStringLiteral(" °")
        );

        torsionJ->setText(
            number(r.torsionConstant, 7) +
            QStringLiteral(" m⁴")
        );

        if (r.allowableChecked) {
            safety->setText(
                number(r.safetyFactor) +
                (
                    r.passes
                    ? QStringLiteral("  |  APROVADO")
                    : QStringLiteral("  |  NÃO APROVADO")
                )
            );

            safety->setStyleSheet(
                r.passes
                ? QStringLiteral("color:#16834a;font-weight:700")
                : QStringLiteral("color:#c43d3d;font-weight:700")
            );

        } else {
            safety->setText(
                QStringLiteral("Não verificado")
            );

            safety->setStyleSheet({});
        }

        method->setText(
            QString::fromStdString(r.method) +
            QStringLiteral("\n") +
            QString::fromStdString(r.methodLimitations)
        );

        QString warningText;

        for (const auto &w : r.warnings) {
            warningText +=
                QStringLiteral("• ") +
                QString::fromStdString(w) +
                '\n';
        }

        warnings->setText(
            warningText.isEmpty()
            ? QStringLiteral("Nenhum aviso.")
            : warningText.trimmed()
        );

        pointsTable->setRowCount(
            static_cast<int>(r.points.size())
        );

        for (
            int i = 0;
            i < static_cast<int>(r.points.size());
            ++i
        ) {
            const auto &pt =
                r.points[static_cast<size_t>(i)];

            QString status;

            switch (pt.status) {
            case torq::PointStatus::InsideMaterial:
                status = QStringLiteral("No material");
                break;

            case torq::PointStatus::InsideHole:
                status = QStringLiteral("No vazio/furo");
                break;

            case torq::PointStatus::OutsideSection:
                status = QStringLiteral("Fora da seção");
                break;

            case torq::PointStatus::NotOnWall:
                status = QStringLiteral("Fora da parede");
                break;
            }

            const QString values[] = {
                number(pt.position.x / kMmToM),
                number(pt.position.y / kMmToM),
                number(pt.tau / kMpaToPa),
                number(pt.tauZx / kMpaToPa),
                number(pt.tauZy / kMpaToPa),
                status
            };

            for (int col = 0; col < 6; ++col) {
                pointsTable->setItem(
                    i,
                    col,
                    new QTableWidgetItem(values[col])
                );
            }
        }

        owner->statusBar()->showMessage(
            QStringLiteral("Análise concluída."),
            5000
        );
    }

    void runAnalysis() {
        if (watcher && watcher->isRunning()) {
            return;
        }

        torq::Geometry geometry;
        QString error;

        if (!buildInputs(geometry, error)) {
            QMessageBox::warning(
                owner,
                QStringLiteral("Geometria inválida"),
                error
            );
            return;
        }

        const auto points = buildQueryPoints(error);

        if (!error.isEmpty()) {
            QMessageBox::warning(
                owner,
                QStringLiteral("Pontos inválidos"),
                error
            );
            return;
        }

        torq::Material material;

        material.name = "Material informado pelo usuário";

        material.G =
            shearModulus->value() * kGpaToPa;

        material.allowableShear =
            allowable->value() * kMpaToPa;

        torq::Load load;

        load.torque =
            torque->value() * kKnMToNm;

        load.length =
            length->value() * kMmToM;

        const int grid =
            static_cast<int>(resolution->value());

        analyzeButton->setEnabled(false);
        inputPanel->setEnabled(false);

        analyzeButton->setText(
            QStringLiteral("Calculando…")
        );

        owner->statusBar()->showMessage(
            QStringLiteral(
                "Executando análise em segundo plano…"
            )
        );

        watcher =
            new QFutureWatcher<torq::AnalysisResult>(owner);

        QObject::connect(
            watcher,
            &QFutureWatcher<torq::AnalysisResult>::finished,
            owner,
            [this]() {
                const auto result = watcher->result();

                watcher->deleteLater();
                watcher = nullptr;

                inputPanel->setEnabled(true);
                analyzeButton->setEnabled(true);

                analyzeButton->setText(
                    QStringLiteral("ANALISAR SEÇÃO")
                );

                displayResult(result);
            }
        );

        watcher->setFuture(
            QtConcurrent::run(
                [geometry, material, load, points, grid]() {
                    return torq::TorsionEngine::analyze(
                        geometry,
                        material,
                        load,
                        points,
                        grid
                    );
                }
            )
        );
    }

    void exportReport() {
        if (!hasResult) {
            return;
        }

        const QString path =
            QFileDialog::getSaveFileName(
                owner,
                QStringLiteral("Exportar relatório"),
                QStringLiteral("TORQ_ANALYZER_relatorio.csv"),
                QStringLiteral("Planilha CSV (*.csv)")
            );

        if (path.isEmpty()) {
            return;
        }

        QFile file(path);

        if (!file.open(
                QIODevice::WriteOnly |
                QIODevice::Text
            )) {
            QMessageBox::critical(
                owner,
                QStringLiteral("Erro"),
                QStringLiteral(
                    "Não foi possível gravar o arquivo."
                )
            );

            return;
        }

        QTextStream out(&file);

        out.setEncoding(QStringConverter::Utf8);

        out << "TORQ ANALYZER;Relatório de análise\n";

        out << "Seção;"
            << QString::fromStdString(lastResult.sectionName)
            << '\n';

        out << "Material;"
            << QString::fromStdString(lastResult.materialName)
            << '\n';

        out << "Método;"
            << QString::fromStdString(lastResult.method)
            << '\n';

        out << "Constante de torção J (m^4);"
            << number(lastResult.torsionConstant, 12)
            << '\n';

        out << "Tensão máxima (MPa);"
            << number(lastResult.tauMax / kMpaToPa, 10)
            << '\n';

        out << "Ângulo de torção (graus);"
            << number(lastResult.twistAngleDeg, 10)
            << '\n';

        out << "Fator de segurança;"
            << number(lastResult.safetyFactor, 10)
            << '\n';

        out << "\nPontos consultados\n";

        out << "X (mm);Y (mm);Tensão (MPa);Tau Zx (MPa);Tau Zy (MPa)\n";

        for (const auto &pt : lastResult.points) {
            out
                << number(pt.position.x / kMmToM) << ';'
                << number(pt.position.y / kMmToM) << ';'
                << number(pt.tau / kMpaToPa) << ';'
                << number(pt.tauZx / kMpaToPa) << ';'
                << number(pt.tauZy / kMpaToPa)
                << '\n';
        }

        file.close();

        owner->statusBar()->showMessage(
            QStringLiteral("Relatório exportado: %1").arg(path),
            6000
        );
    }
};

MainWindow::MainWindow(QWidget *parent)
    : QMainWindow(parent),
      d(std::make_unique<Impl>()) {

    d->owner = this;

    setWindowTitle(
        QStringLiteral("TORQ ANALYZER | Análise de torção")
    );

    resize(1180, 780);
    setMinimumSize(980, 650);

    auto *central = new QWidget(this);

    auto *root = new QVBoxLayout(central);

    root->setContentsMargins(18, 16, 18, 14);
    root->setSpacing(12);

    auto *header = new QHBoxLayout;

    auto *brand = new QLabel(
        QStringLiteral("TORQ ANALYZER"),
        central
    );

    brand->setStyleSheet(
        QStringLiteral(
            "font-size:22px;font-weight:800;letter-spacing:1px"
        )
    );

    auto *subtitle = new QLabel(
        QStringLiteral(
            "Análise de tensões de cisalhamento e ângulo de torção"
        ),
        central
    );

    subtitle->setStyleSheet(
        QStringLiteral("color:#78818c;font-size:12px")
    );

    auto *headerText = new QVBoxLayout;

    headerText->addWidget(brand);
    headerText->addWidget(subtitle);

    header->addLayout(headerText);
    header->addStretch();

    auto *version = new QLabel(
        QStringLiteral("C++17  •  Qt 6  •  SI internamente"),
        central
    );

    version->setStyleSheet(
        QStringLiteral("color:#78818c")
    );

    header->addWidget(version);

    root->addLayout(header);

    auto *splitter = new QSplitter(
        Qt::Horizontal,
        central
    );

    auto *scroll = new QScrollArea(splitter);

    scroll->setWidgetResizable(true);
    scroll->setMinimumWidth(390);

    d->inputPanel = new QWidget;

    auto *inputPanel = d->inputPanel;

    auto *inputLayout = new QVBoxLayout(inputPanel);

    inputLayout->setContentsMargins(
        2,
        2,
        12,
        2
    );

    auto *geometryBox = new QGroupBox(
        QStringLiteral("1. Geometria da seção"),
        inputPanel
    );

    auto *geometryForm = new QVBoxLayout(geometryBox);

    d->sectionType = new QComboBox(geometryBox);

    d->sectionType->addItems({
        QStringLiteral("Circular maciça"),
        QStringLiteral("Circular vazada"),
        QStringLiteral("Retangular maciça"),
        QStringLiteral("Retangular vazada"),
        QStringLiteral("Fechada de parede fina (personalizada)"),
        QStringLiteral("Poligonal maciça (personalizada)"),
        QStringLiteral("Poligonal vazada (personalizada)")
    });

    geometryForm->addWidget(
        d->makeRow(
            QStringLiteral("Tipo de seção"),
            d->sectionType,
            geometryBox
        )
    );

    d->outerD = makeSpin(
        50,
        0.001,
        1000000,
        3,
        QStringLiteral(" mm")
    );

    d->innerD = makeSpin(
        25,
        0.001,
        999999,
        3,
        QStringLiteral(" mm")
    );

    d->width = makeSpin(
        100,
        0.001,
        1000000,
        3,
        QStringLiteral(" mm")
    );

    d->height = makeSpin(
        100,
        0.001,
        1000000,
        3,
        QStringLiteral(" mm")
    );

    d->thickness = makeSpin(
        5,
        0.001,
        499999,
        3,
        QStringLiteral(" mm")
    );

    d->outerDRow = d->makeRow(
        QStringLiteral("Diâmetro externo"),
        d->outerD,
        geometryBox
    );

    d->innerDRow = d->makeRow(
        QStringLiteral("Diâmetro interno"),
        d->innerD,
        geometryBox
    );

    d->widthRow = d->makeRow(
        QStringLiteral("Largura externa"),
        d->width,
        geometryBox
    );

    d->heightRow = d->makeRow(
        QStringLiteral("Altura externa"),
        d->height,
        geometryBox
    );

    d->thicknessRow = d->makeRow(
        QStringLiteral("Espessura"),
        d->thickness,
        geometryBox
    );

    for (QWidget *row : {
        d->outerDRow,
        d->innerDRow,
        d->widthRow,
        d->heightRow,
        d->thicknessRow
    }) {
        geometryForm->addWidget(row);
    }

    d->vertices = new QPlainTextEdit(geometryBox);

    d->vertices->setMaximumHeight(125);

    d->vertices->setPlaceholderText(
        QStringLiteral(
            "Vértices: x;y (mm), um por linha"
        )
    );

    d->verticesRow = d->makeRow(
        QStringLiteral("Vértices"),
        d->vertices,
        geometryBox
    );

    geometryForm->addWidget(d->verticesRow);

    d->holes = new QPlainTextEdit(geometryBox);

    d->holes->setMaximumHeight(100);

    d->holesRow = d->makeRow(
        QStringLiteral("Furos"),
        d->holes,
        geometryBox
    );

    geometryForm->addWidget(d->holesRow);

    inputLayout->addWidget(geometryBox);

    auto *materialBox = new QGroupBox(
        QStringLiteral("2. Material"),
        inputPanel
    );

    auto *materialForm = new QFormLayout(materialBox);

    d->shearModulus = makeSpin(
        80,
        0.000001,
        1000000,
        4,
        QStringLiteral(" GPa")
    );

    d->allowable = makeSpin(
        100,
        0.000001,
        1000000,
        4,
        QStringLiteral(" MPa")
    );

    materialForm->addRow(
        QStringLiteral("Módulo transversal G"),
        d->shearModulus
    );

    materialForm->addRow(
        QStringLiteral("Tensão admissível"),
        d->allowable
    );

    inputLayout->addWidget(materialBox);

    auto *loadBox = new QGroupBox(
        QStringLiteral("3. Carregamento e análise"),
        inputPanel
    );

    auto *loadForm = new QFormLayout(loadBox);

    d->torque = makeSpin(
        1,
        -1.0e9,
        1.0e9,
        5,
        QStringLiteral(" kN·m")
    );

    d->length = makeSpin(
        1000,
        0.001,
        1.0e9,
        3,
        QStringLiteral(" mm")
    );

    d->resolution = makeSpin(
        160,
        20,
        800,
        0,
        QStringLiteral(" células")
    );

    loadForm->addRow(
        QStringLiteral("Torque aplicado T"),
        d->torque
    );

    loadForm->addRow(
        QStringLiteral("Comprimento L"),
        d->length
    );

    loadForm->addRow(
        QStringLiteral("Resolução numérica"),
        d->resolution
    );

    auto *resolutionHint = new QLabel(
        QStringLiteral(
            "A resolução é usada apenas nos métodos numéricos. "
            "Valores maiores aumentam o custo computacional."
        ),
        loadBox
    );

    resolutionHint->setWordWrap(true);

    resolutionHint->setStyleSheet(
        QStringLiteral("color:#78818c;font-size:11px")
    );

    loadForm->addRow(resolutionHint);

    inputLayout->addWidget(loadBox);

    auto *pointsBox = new QGroupBox(
        QStringLiteral("4. Pontos de consulta (opcional)"),
        inputPanel
    );

    auto *pointsLayout = new QVBoxLayout(pointsBox);

    d->queryPoints = new QPlainTextEdit(pointsBox);

    d->queryPoints->setMaximumHeight(105);

    d->queryPoints->setPlaceholderText(
        QStringLiteral(
            "Um ponto por linha: x;y (mm)\n"
            "Ex.:\n"
            "0;0\n"
            "20;0\n"
            "0;20"
        )
    );

    pointsLayout->addWidget(d->queryPoints);

    auto *pointsHint = new QLabel(
        QStringLiteral(
            "Para seções personalizadas, informe as coordenadas "
            "no mesmo sistema usado nos vértices. Deixe vazio "
            "se não desejar consultar pontos específicos."
        ),
        pointsBox
    );

    pointsHint->setWordWrap(true);

    pointsHint->setStyleSheet(
        QStringLiteral("color:#78818c;font-size:11px")
    );

    pointsLayout->addWidget(pointsHint);

    inputLayout->addWidget(pointsBox);

    auto *actions = new QHBoxLayout;

    d->analyzeButton = new QPushButton(
        QStringLiteral("ANALISAR SEÇÃO"),
        inputPanel
    );

    d->analyzeButton->setMinimumHeight(42);

    d->analyzeButton->setStyleSheet(
        QStringLiteral(
            "QPushButton{background:#1769aa;color:white;"
            "font-weight:700;border:0;border-radius:6px;"
            "padding:8px 14px}"
            " QPushButton:hover{background:#12588f}"
            " QPushButton:disabled{background:#8795a3}"
        )
    );

    d->exportButton = new QPushButton(
        QStringLiteral("Exportar CSV"),
        inputPanel
    );

    d->exportButton->setEnabled(false);

    actions->addWidget(d->analyzeButton, 2);
    actions->addWidget(d->exportButton, 1);

    inputLayout->addLayout(actions);
    inputLayout->addStretch();

    scroll->setWidget(inputPanel);

    auto *right = new QWidget(splitter);

    auto *rightLayout = new QVBoxLayout(right);

    rightLayout->setContentsMargins(8, 2, 2, 2);

    auto *previewBox = new QGroupBox(
        QStringLiteral("Visualização da seção"),
        right
    );

    auto *previewLayout = new QVBoxLayout(previewBox);

    d->preview = new SectionPreview(previewBox);

    previewLayout->addWidget(d->preview);

    rightLayout->addWidget(previewBox, 2);

    auto *resultsBox = new QGroupBox(
        QStringLiteral("Resultados da análise"),
        right
    );

    auto *resultsLayout = new QVBoxLayout(resultsBox);

    auto *cards = new QGridLayout;

    auto addMetric = [&](
        int row,
        int col,
        const QString &caption,
        QLabel **value
    ) {
        auto *card = new QFrame(resultsBox);

        card->setFrameShape(QFrame::StyledPanel);

        auto *v = new QVBoxLayout(card);

        v->setContentsMargins(10, 8, 10, 8);

        auto *c = new QLabel(caption, card);

        c->setStyleSheet(
            QStringLiteral("color:#78818c;font-size:11px")
        );

        *value = new QLabel(
            QStringLiteral("—"),
            card
        );

        (*value)->setStyleSheet(
            QStringLiteral("font-size:19px;font-weight:700")
        );

        v->addWidget(c);
        v->addWidget(*value);

        cards->addWidget(card, row, col);
    };

    addMetric(
        0,
        0,
        QStringLiteral("TENSÃO MÁXIMA"),
        &d->tauMax
    );

    addMetric(
        0,
        1,
        QStringLiteral("ÂNGULO DE TORÇÃO"),
        &d->twist
    );

    addMetric(
        1,
        0,
        QStringLiteral("CONSTANTE DE TORÇÃO J"),
        &d->torsionJ
    );

    addMetric(
        1,
        1,
        QStringLiteral("VERIFICAÇÃO ADMISSÍVEL"),
        &d->safety
    );

    resultsLayout->addLayout(cards);

    auto *meta = new QFormLayout;

    d->geometryLabel = new QLabel(
        QStringLiteral("—"),
        resultsBox
    );

    d->materialLabel = new QLabel(
        QStringLiteral("—"),
        resultsBox
    );

    d->loadLabel = new QLabel(
        QStringLiteral("—"),
        resultsBox
    );

    d->method = new QLabel(
        QStringLiteral("Aguardando análise."),
        resultsBox
    );

    d->method->setWordWrap(true);

    d->warnings = new QLabel(
        QStringLiteral("—"),
        resultsBox
    );

    d->warnings->setWordWrap(true);

    meta->addRow(
        QStringLiteral("Seção"),
        d->geometryLabel
    );

    meta->addRow(
        QStringLiteral("Material"),
        d->materialLabel
    );

    meta->addRow(
        QStringLiteral("Carregamento"),
        d->loadLabel
    );

    meta->addRow(
        QStringLiteral("Método e limitações"),
        d->method
    );

    meta->addRow(
        QStringLiteral("Avisos"),
        d->warnings
    );

    resultsLayout->addLayout(meta);

    auto *tabs = new QTabWidget(right);

    d->pointsTable = new QTableWidget(
        0,
        6,
        tabs
    );

    d->pointsTable->setHorizontalHeaderLabels({
        QStringLiteral("X (mm)"),
        QStringLiteral("Y (mm)"),
        QStringLiteral("τ (MPa)"),
        QStringLiteral("τzx (MPa)"),
        QStringLiteral("τzy (MPa)"),
        QStringLiteral("Situação")
    });

    d->pointsTable->horizontalHeader()->setSectionResizeMode(
        QHeaderView::Stretch
    );

    d->pointsTable->verticalHeader()->setVisible(false);

    d->pointsTable->setEditTriggers(
        QAbstractItemView::NoEditTriggers
    );

    d->pointsTable->setAlternatingRowColors(true);

    tabs->addTab(
        d->pointsTable,
        QStringLiteral("Tensões nos pontos")
    );

    rightLayout->addWidget(resultsBox, 2);
    rightLayout->addWidget(tabs, 1);

    splitter->addWidget(scroll);
    splitter->addWidget(right);

    splitter->setStretchFactor(0, 0);
    splitter->setStretchFactor(1, 1);

    splitter->setSizes({430, 750});

    root->addWidget(splitter, 1);

    auto *footer = new QLabel(
        QStringLiteral(
            "Ferramenta de engenharia — confira as hipóteses "
            "e limitações do método antes de utilizar resultados "
            "em projeto executivo."
        ),
        central
    );

    footer->setStyleSheet(
        QStringLiteral("color:#78818c;font-size:10px")
    );

    footer->setWordWrap(true);

    root->addWidget(footer);

    setCentralWidget(central);

    statusBar()->showMessage(
        QStringLiteral("Pronto para análise.")
    );

    connect(
        d->sectionType,
        qOverload<int>(&QComboBox::currentIndexChanged),
        this,
        [this]() {
            d->updateFields();
            d->updatePreview();
        }
    );

    const auto refreshGeometry = [this]() {
        d->invalidateResult();
        d->updatePreview();
    };

    const auto invalidate = [this]() {
        d->invalidateResult();
    };

    for (QDoubleSpinBox *spin : {
        d->outerD,
        d->innerD,
        d->width,
        d->height,
        d->thickness
    }) {
        connect(
            spin,
            qOverload<double>(&QDoubleSpinBox::valueChanged),
            this,
            refreshGeometry
        );
    }

    for (QDoubleSpinBox *spin : {
        d->torque,
        d->length,
        d->shearModulus,
        d->allowable,
        d->resolution
    }) {
        connect(
            spin,
            qOverload<double>(&QDoubleSpinBox::valueChanged),
            this,
            invalidate
        );
    }

    connect(
        d->vertices,
        &QPlainTextEdit::textChanged,
        this,
        refreshGeometry
    );

    connect(
        d->holes,
        &QPlainTextEdit::textChanged,
        this,
        refreshGeometry
    );

    connect(
        d->queryPoints,
        &QPlainTextEdit::textChanged,
        this,
        invalidate
    );

    connect(
        d->analyzeButton,
        &QPushButton::clicked,
        this,
        [this]() {
            d->runAnalysis();
        }
    );

    connect(
        d->exportButton,
        &QPushButton::clicked,
        this,
        [this]() {
            d->exportReport();
        }
    );

    d->updateFields();
    d->updatePreview();
}

MainWindow::~MainWindow() = default;

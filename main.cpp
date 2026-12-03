#include <QApplication>
#include <QCoreApplication>
#include <QGuiApplication>
#include <QScreen>
#include <QThreadPool>

#include <fluid.h>
#include "FluidBenchmark.h"
//#include <rayview.h>

int main(int argc, char* argv[])
{
	for (int i = 1; i < argc; ++i) {
		if (QString::fromLocal8Bit(argv[i]) == QStringLiteral("--benchmark")) {
			QCoreApplication app(argc, argv);
			return runFluidBenchmark(app.arguments());
		}
	}

	QApplication app(argc, argv);

#ifdef __EMSCRIPTEN__
	// Match the four workers preallocated by the wasm_multithread build.
	QThreadPool::globalInstance()->setMaxThreadCount(4);
#endif

	//RayView* view = new RayView();
	//view->show();

	fluid* view2 = new fluid();
	view2->setupScene();
	if (const QScreen* screen = QGuiApplication::primaryScreen()) {
		const QSize availableSize = screen->availableGeometry().size();
		if (!availableSize.isEmpty()) {
#ifdef __EMSCRIPTEN__
			view2->resize(availableSize);
#else
			view2->resize(view2->size().boundedTo(availableSize));
#endif
		}
	}
	view2->show();

	app.exec();
}
